#!/usr/bin/env python3
"""
ATAC-seq QC Visualization - Full report (V8 dashboard + v2 boxplots)

One script, reads the collect_atac_qc.py JSONs once, writes all plots:
1. atac_qc_dashboard.png - 8 bar plots with single color scheme          (V8)
2. atac_analysis.png - 3 rows: scatter, nucleosome fractions, fragment distribution (V8)
3. atac_sequencing_depth.png - Stacked assigned pairs/unique fragments   (V8)
4. atac_qc_boxplots.png - same 8 QC metrics as boxplots                   (v2)
5. atac_fragment_distribution.png - mean +/- 1 SD fragment size curve     (v2)
6. atac_qc_summary.tsv

Uses current collect_atac_qc.py summaries (schema >=4): primary read ends,
assigned pairs, and unique fragments remain distinct; RNA-cell medians include
zero-count cells. Fragment-size summaries use the collector's reservoir samples
and saved bins. No BAMs or FASTQs are read.

Usage:
  python plot_atac_qc_v2.py --stats-dir QC_STATS --output-dir FIGURES
"""

import json
import re
import pandas as pd
import numpy as np
import matplotlib
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
import matplotlib.patheffects as path_effects
from pathlib import Path
from scipy.ndimage import gaussian_filter1d
import argparse

# ============================================================================
# STYLING
# ============================================================================

plt.rcParams['font.family'] = 'sans-serif'
plt.rcParams['font.sans-serif'] = ['Arial', 'DejaVu Sans', 'Liberation Sans']
plt.rcParams['font.size'] = 10
plt.rcParams['axes.labelsize'] = 11
plt.rcParams['axes.titlesize'] = 12
plt.rcParams['xtick.labelsize'] = 8
plt.rcParams['ytick.labelsize'] = 9
plt.rcParams['legend.fontsize'] = 9
plt.rcParams['axes.spines.top'] = False
plt.rcParams['axes.spines.right'] = False
plt.rcParams['axes.grid'] = False
plt.rcParams['axes.edgecolor'] = '#666666'
plt.rcParams['axes.linewidth'] = 1.0

ALL_LIBRARIES = list(range(1, 41))

# Colors - teal theme like RNA plots
BAR_COLOR = '#00838F'  # Teal
MEDIAN_COLOR = '#D32F2F'  # Red
IN_CELLS_COLOR = '#4CAF50'  # Green
NOT_IN_CELLS_COLOR = '#BDBDBD'  # Grey

# ----------------------------------------------------------------------------
# v2 boxplot / aggregated-fragment styling (applied only to those two plots)
# ----------------------------------------------------------------------------
_V8_RC_KEYS = ['font.family', 'font.sans-serif', 'font.size', 'axes.labelsize',
               'axes.titlesize', 'xtick.labelsize', 'ytick.labelsize', 'legend.fontsize',
               'axes.spines.top', 'axes.spines.right', 'axes.grid', 'axes.edgecolor',
               'axes.linewidth']
V2_RC = {k: matplotlib.rcParamsDefault[k] for k in _V8_RC_KEYS}
V2_RC.update({
    'font.family': 'sans-serif',
    'font.sans-serif': ['Arial', 'DejaVu Sans'],
    'font.size': 10,
    'axes.linewidth': 0.8,
    'axes.edgecolor': '#333333',
})

# Color palette - semantic by data type
COLOR_COUNT = '#f0c93a'      # Yellow - counts/cells
COLOR_PERCENT = '#6ab04c'    # Green - percentages
COLOR_DEPTH = '#22a6b3'      # Cyan - sequencing depth per cell
COLOR_RATE = '#eb8c34'       # Orange - rates (mapping, duplication)
BOX_BLUE = '#4a90d9'


def fmt_num(val, dec=1):
    if pd.isna(val):
        return 'NA'
    if val >= 1e9:
        return f'{val/1e9:.{dec}f}B'
    if val >= 1e6:
        return f'{val/1e6:.{dec}f}M'
    if val >= 1e3:
        return f'{val/1e3:.{dec}f}k'
    return f'{val:.0f}'


def add_outlined_text(ax, x, y, text, fontsize=8, color='white'):
    txt = ax.text(x, y, text, ha='center', va='center', fontsize=fontsize,
                  fontweight='bold', color=color)
    txt.set_path_effects([
        path_effects.Stroke(linewidth=2, foreground='black'),
        path_effects.Normal()
    ])
    return txt


# ============================================================================
# DATA LOADING
# ============================================================================

def load_all_stats(stats_dir):
    stats_dir = Path(stats_dir)
    data_list = []
    frag_hists = {}

    json_files = list(stats_dir.glob("library_*_stats.json"))
    if not json_files:
        json_files = list(stats_dir.glob("*_stats.json"))

    print(f"Found {len(json_files)} stats files")

    seen = set()
    for jf in sorted(json_files):
        with open(jf) as f:
            stats = json.load(f)
        lib_num = stats.get('library_number', stats.get('Library_Number'))
        if lib_num is None:
            match = re.fullmatch(r'library_(\d+)_stats', jf.stem)
            if match is None:
                raise ValueError(f'{jf}: library_number is missing')
            lib_num = match.group(1)
        lib_num = int(lib_num)
        if lib_num not in ALL_LIBRARIES or lib_num in seen:
            raise ValueError(f'{jf}: unexpected or duplicate library number {lib_num}')
        seen.add(lib_num)
        stats['library_number'] = lib_num
        if stats.get('qc_schema_version', 0) < 4:
            raise ValueError(f'{jf}: current primary-read/zero-inclusive QC summaries are required (schema >=4)')
        required = (
            'valid_bc_no_mito_num_cells', 'valid_bc_no_mito_frac_read_pairs',
            'valid_bc_no_mito_median_read_pairs_per_cell', 'valid_bc_no_mito_median_frags_per_cell',
            'valid_bc_no_mito_frac_frags', 'valid_bc_no_mito_total_frags',
            'mapping_rate', 'duplicate_rate', 'mito_fraction', 'total_read_pairs',
            'total_fragments', 'valid_bc_all_reads_total_read_pairs', 'valid_bc_all_reads_total_frags',
        )
        missing = [key for key in required if key not in stats]
        if missing:
            raise ValueError(f'{jf}: missing current QC metrics: {", ".join(missing)}')

        bins = np.asarray(stats.pop('frag_size_bins', []), dtype=float)
        histograms = {}
        for sl in ['all_bc_all_reads', 'all_bc_no_mito', 'valid_bc_all_reads', 'valid_bc_no_mito']:
            hk = f'{sl}_frag_size_hist'
            if hk not in stats:
                continue
            hist = np.asarray(stats.pop(hk), dtype=float)
            if (hist.ndim != 1 or bins.ndim != 1 or len(hist) != len(bins)
                    or len(bins) < 2 or not np.isfinite(hist).all() or (hist < 0).any()
                    or not np.isfinite(bins).all() or np.diff(bins)[0] <= 0
                    or not np.allclose(np.diff(bins), np.diff(bins)[0])):
                raise ValueError(f'{jf}: invalid histogram or bin grid for {sl}')
            if hist.sum() > 0:
                histograms[sl] = hist
        if histograms:
            if 'bins' in frag_hists and not np.array_equal(frag_hists['bins'], bins):
                raise ValueError(f'{jf}: fragment histogram bin grids differ between libraries')
            frag_hists['bins'] = bins
            frag_hists[lib_num] = histograms
        if stats.get('valid_bc_no_mito_total_frags', 0) > 0 and 'valid_bc_no_mito' not in histograms:
            raise ValueError(f'{jf}: nonzero RNA-cell fragments but no matching size histogram')
        data_list.append(stats)

    if not data_list:
        return None, None

    df = pd.DataFrame(data_list).sort_values('library_number').reset_index(drop=True)
    return df, frag_hists


# ============================================================================
# VISUALIZER
# ============================================================================

class ATACQCVisualizer:
    def __init__(self, stats_dir, output_dir="atac_plots", interactive=False):
        self.stats_dir = Path(stats_dir)
        self.output_dir = Path(output_dir)
        self.output_dir.mkdir(parents=True, exist_ok=True)
        self.interactive = interactive
        self.data = None
        self.frag_hists = None
        self.data_by_lib = {}

    def load_data(self):
        self.data, self.frag_hists = load_all_stats(self.stats_dir)
        if self.data is not None:
            print(f"Loaded {len(self.data)} libraries")

            for _, row in self.data.iterrows():
                lib_num = int(row['library_number'])
                self.data_by_lib[lib_num] = row

            expected = set(ALL_LIBRARIES)
            found = set(self.data_by_lib.keys())
            missing = sorted(expected - found)

            if missing:
                print(f"MISSING LIBRARIES ({len(missing)}): {', '.join(map(str, missing))}")
            else:
                print("All 40 libraries present")

            # Report fragment histogram availability PER SLICE
            if self.frag_hists:
                slices = ['all_bc_all_reads', 'all_bc_no_mito', 'valid_bc_all_reads', 'valid_bc_no_mito']
                print("\nFragment histogram data per slice:")
                for sl in slices:
                    libs_with_slice = [k for k in self.frag_hists.keys()
                                       if k != 'bins' and sl in self.frag_hists.get(k, {})]
                    print(f"  {sl}: {len(libs_with_slice)} libraries")

        return self.data

    def _save(self, name):
        plt.savefig(self.output_dir / f'{name}.png', dpi=200, bbox_inches='tight', facecolor='white')
        print(f"  Saved: {name}.png")
        if self.interactive:
            plt.show()
        else:
            plt.close()

    def _get_values_for_all_libs(self, metric):
        values = []
        for lib_num in ALL_LIBRARIES:
            if lib_num in self.data_by_lib and metric in self.data_by_lib[lib_num]:
                val = self.data_by_lib[lib_num][metric]
                values.append(val if pd.notna(val) else np.nan)
            else:
                values.append(np.nan)
        return np.array(values)

    def _setup_xaxis_1_to_40(self, ax):
        x = np.arange(40)
        ax.set_xticks(x)
        ax.set_xticklabels([str(i) for i in ALL_LIBRARIES], fontsize=7)
        ax.set_xlabel('Library', fontsize=10)
        ax.set_xlim(-0.5, 39.5)
        return x

    def _bar_plot(self, ax, metric, title, ylabel=None, fmt_k=False, pct=False):
        """Simple bar plot with single color and median line."""
        vals = self._get_values_for_all_libs(metric)
        x = self._setup_xaxis_1_to_40(ax)

        # Single color for all bars
        for i, val in enumerate(vals):
            if not np.isnan(val):
                ax.bar(i, val, color=BAR_COLOR, edgecolor='white', linewidth=0.5, width=0.8)

        # Median line
        valid_vals = vals[~np.isnan(vals)]
        if len(valid_vals) > 0:
            median_val = np.median(valid_vals)
            ax.axhline(median_val, color=MEDIAN_COLOR, linestyle='--', linewidth=2, alpha=0.8)
            ax.text(39.8, median_val, f'median: {fmt_num(median_val) if fmt_k else f"{median_val:.1f}"}',
                    va='center', ha='left', fontsize=9, color=MEDIAN_COLOR, fontweight='bold')

        ax.set_ylabel(ylabel or title, fontsize=10)
        ax.set_title(title, fontsize=11, fontweight='600')

        if fmt_k:
            ax.yaxis.set_major_formatter(plt.FuncFormatter(lambda v, p: fmt_num(v, 1)))

        # Auto-scale y-axis with padding, cap at 100 for percentage plots
        if len(valid_vals) > 0:
            ymax = np.nanmax(vals) * 1.15
            if pct:
                ymax = min(ymax, 100)
            ax.set_ylim(0, ymax if ymax > 0 else 1)

    # ========================================================================
    # DASHBOARD
    # ========================================================================

    def plot_qc_dashboard(self):
        """8 bar plots in a 4x2 grid."""
        fig, axes = plt.subplots(4, 2, figsize=(16, 16), facecolor='white')
        fig.suptitle('ATAC-seq QC Dashboard', fontsize=16, fontweight='700', y=0.995)

        prefix = 'valid_bc_no_mito'

        plots = [
            (f'{prefix}_num_cells', 'RNA-called Cells (including zero ATAC counts)', 'Cells', True, False),
            (f'{prefix}_frac_read_pairs', 'RNA-cell Non-chrM Pairs / All Assigned Pairs', '%', False, True),
            (f'{prefix}_median_read_pairs_per_cell', 'Median Assigned Pairs per RNA Cell (no chrM)', 'Pairs', True, False),
            (f'{prefix}_median_frags_per_cell', 'Median Unique Fragments per RNA Cell (no chrM)', 'Fragments', True, False),
            ('mapping_rate', 'Mapped Primary Read Ends / All Primary Read Ends', '%', False, True),
            ('duplicate_rate', 'Duplicate Primary Read Ends / All Primary Read Ends', '%', False, True),
            ('mito_fraction', 'chrM Primary Read Ends / Mapped Primary Read Ends', '%', False, True),
            (f'{prefix}_frac_frags', 'RNA-cell Non-chrM Fragments / All Unique Fragments', '%', False, True),
        ]

        for idx, (metric, title, ylabel, fmt_k, pct) in enumerate(plots):
            ax = axes.flatten()[idx]
            self._bar_plot(ax, metric, title, ylabel, fmt_k, pct)

        fig.text(0.5, 0.005, 'Per-cell medians include every paired RNA-called cell, including zeros. Counts refer to the barcode-assigned BAM and collapsed fragment file.',
                 ha='center', fontsize=9)
        plt.tight_layout(rect=[0, 0.025, 1, 0.98])
        self._save('atac_qc_dashboard')

    # ========================================================================
    # ANALYSIS PLOTS
    # ========================================================================

    def plot_analysis(self):
        """3 rows: Scatter, Nucleosome Fractions, Fragment Distribution."""
        prefix = 'valid_bc_no_mito'

        fig = plt.figure(figsize=(16, 20), facecolor='white')
        gs = GridSpec(3, 1, figure=fig, height_ratios=[1, 1, 1.2], hspace=0.35,
                      left=0.08, right=0.86, bottom=0.06, top=0.92)

        fig.suptitle('ATAC-seq Analysis: Cell Depth & Fragment Patterns',
                     fontsize=16, fontweight='700', y=0.98)

        # Row 1: Library Efficiency Scatter
        ax1 = fig.add_subplot(gs[0])
        self._plot_efficiency_scatter(ax1, prefix)

        # Row 2: Nucleosome Fractions
        ax2 = fig.add_subplot(gs[1])
        self._plot_nucleosome_fractions(ax2, prefix)

        # Row 3: Fragment Size Distribution
        ax3 = fig.add_subplot(gs[2])
        self._plot_fragment_distribution(ax3)

        fig.text(0.5, 0.015, 'Depth medians include zero-count RNA-called cells. Fragment lengths use the collector\'s reservoir samples; curves are normalized within the saved size range.',
                 ha='center', fontsize=9)
        self._save('atac_analysis')

    def _plot_efficiency_scatter(self, ax, prefix):
        """Scatter of library medians; reference slopes are not quality cutoffs."""
        x_metric = f'{prefix}_median_read_pairs_per_cell'
        y_metric = f'{prefix}_median_frags_per_cell'
        color_metric = f'{prefix}_frac_read_pairs'

        x_vals = self._get_values_for_all_libs(x_metric)
        y_vals = self._get_values_for_all_libs(y_metric)
        c_vals = self._get_values_for_all_libs(color_metric)

        mask = np.isfinite(x_vals) & np.isfinite(y_vals) & np.isfinite(c_vals)

        if mask.sum() == 0:
            ax.text(0.5, 0.5, 'No data available', ha='center', va='center', transform=ax.transAxes)
            return

        x_plot = x_vals[mask]
        y_plot = y_vals[mask]
        c_plot = c_vals[mask]
        libs_plot = np.array(ALL_LIBRARIES)[mask]

        # Reference lines
        x_range = np.linspace(np.nanmin(x_plot) * 0.8, np.nanmax(x_plot) * 1.1, 100)
        ax.plot(x_range, x_range * 0.08, '--', color='#FF9800', alpha=0.7, lw=2, label='y/x = 0.08')
        ax.plot(x_range, x_range * 0.12, '-', color='#4CAF50', alpha=0.7, lw=2, label='y/x = 0.12')
        ax.plot(x_range, x_range * 0.16, '--', color='#2196F3', alpha=0.7, lw=2, label='y/x = 0.16')

        scatter = ax.scatter(x_plot, y_plot, c=c_plot, s=200, cmap='RdYlGn',
                             edgecolors='#333333', linewidth=1.5, alpha=0.9,
                             vmin=np.nanmin(c_plot), vmax=np.nanmax(c_plot))

        for i, lib_num in enumerate(libs_plot):
            add_outlined_text(ax, x_plot[i], y_plot[i], str(lib_num), fontsize=8)

        ax.set_xlabel('Median Assigned Pairs per RNA Cell (no chrM; includes zeros)', fontsize=11, fontweight='500')
        ax.set_ylabel('Median Unique Fragments per RNA Cell (no chrM)', fontsize=11, fontweight='500')
        ax.set_title('Library Cell-depth Comparison', fontsize=12, fontweight='600', pad=10)

        ax.legend(loc='upper left', fontsize=9, title='Reference slopes, not quality cutoffs')

        cbar = plt.colorbar(scatter, ax=ax, fraction=0.02, pad=0.01)
        cbar.set_label('RNA-cell non-chrM pairs / all assigned pairs (%)', fontsize=9, rotation=270, labelpad=15)

        ax.yaxis.grid(True, alpha=0.3, linestyle=':')
        ax.xaxis.grid(True, alpha=0.3, linestyle=':')

        ax.xaxis.set_major_formatter(plt.FuncFormatter(lambda v, p: fmt_num(v, 1)))
        ax.yaxis.set_major_formatter(plt.FuncFormatter(lambda v, p: fmt_num(v, 1)))

    def _plot_nucleosome_fractions(self, ax, prefix):
        """Display the collector's sampled size classes without renormalizing."""
        nfr = self._get_values_for_all_libs(f'{prefix}_nfr_fraction')
        mono = self._get_values_for_all_libs(f'{prefix}_mono_nuc_fraction')
        di = self._get_values_for_all_libs(f'{prefix}_di_nuc_fraction')

        x = self._setup_xaxis_1_to_40(ax)

        ax.bar(x, nfr, color='#4CAF50', edgecolor='white', lw=0.3,
               width=0.8, label='NFR (<147bp)')
        ax.bar(x, mono, bottom=nfr, color='#2196F3',
               edgecolor='white', lw=0.3, width=0.8, label='147 to <294bp')
        ax.bar(x, di, bottom=nfr + mono,
               color='#9C27B0', edgecolor='white', lw=0.3, width=0.8, label='294 to <441bp')
        ax.bar(x, np.maximum(100 - nfr - mono - di, 0), bottom=nfr + mono + di,
               color='#BDBDBD', edgecolor='white', lw=0.3, width=0.8, label='≥441bp')

        ax.set_ylabel('Fraction (%)', fontsize=10)
        ax.set_title('Fragment-length Classes (sampled RNA-cell fragments, no chrM)', fontsize=12, fontweight='600')
        ax.set_ylim(0, 105)
        ax.legend(loc='upper right', fontsize=9, ncol=4)
        ax.yaxis.grid(True, alpha=0.3, linestyle=':')
        ax.set_axisbelow(True)

    def _plot_fragment_distribution(self, ax):
        """Keep the same RNA-called/nonmitochondrial population in every library."""
        if not self.frag_hists or 'bins' not in self.frag_hists:
            ax.text(0.5, 0.5, 'No fragment size data', ha='center', va='center',
                    transform=ax.transAxes, fontsize=12, color='#666')
            ax.set_title('Fragment Size Distribution', fontsize=12, fontweight='600')
            return

        left_edges = np.asarray(self.frag_hists['bins'])
        bin_width = left_edges[1] - left_edges[0]
        bins = left_edges + bin_width / 2
        best_slice = 'valid_bc_no_mito'

        cmap = plt.cm.viridis
        libs_with_data = []

        for lib_num in ALL_LIBRARIES:
            if lib_num not in self.frag_hists:
                continue
            lib_h = self.frag_hists[lib_num]
            if best_slice not in lib_h:
                continue

            h = np.array(lib_h[best_slice])
            if h.sum() == 0:
                continue

            h_norm = h / h.sum()
            h_smooth = gaussian_filter1d(h_norm, sigma=1.5)

            color = cmap((lib_num - 1) / 39)
            ax.plot(bins, h_smooth, color=color, alpha=0.7,
                    linewidth=1.5, label=str(lib_num))
            libs_with_data.append(lib_num)

        # Nucleosome markers
        ax.axvline(147, color='#555555', ls='--', lw=2, alpha=0.7)
        ax.axvline(294, color='#555555', ls=':', lw=2, alpha=0.7)
        ax.axvline(441, color='#555555', ls=':', lw=1.5, alpha=0.5)

        ymax = ax.get_ylim()[1]
        ax.text(60, ymax * 0.95, 'NFR', fontsize=11, ha='center', fontweight='600')
        ax.text(147, ymax * 0.88, 'Mono-nuc\n(147bp)', fontsize=9, ha='center', color='#444')
        ax.text(294, ymax * 0.88, 'Di-nuc\n(294bp)', fontsize=9, ha='center', color='#444')
        ax.text(441, ymax * 0.78, 'Tri-nuc\n(441bp)', fontsize=8, ha='center', color='#666')

        ax.set_xlabel('Fragment Size (bp)', fontsize=11, fontweight='500')
        ax.set_ylabel(f'Fraction per {bin_width:g} bp bin', fontsize=11, fontweight='500')
        ax.set_title(f'Fragment Size Distribution (n={len(libs_with_data)} libraries, RNA-called cells, no chrM)',
                     fontsize=12, fontweight='600')
        ax.set_xlim(left_edges[0], left_edges[-1] + bin_width)

        if libs_with_data:
            ncol = 5 if len(libs_with_data) > 20 else 4
            ax.legend(bbox_to_anchor=(1.02, 1), loc='upper left', fontsize=7,
                      title='Library', title_fontsize=9, ncol=ncol, frameon=True)

    # ========================================================================
    # SEQUENCING DEPTH
    # ========================================================================

    def plot_sequencing_depth(self):
        """Stack matching all-chromosome populations, retaining mitochondrial counts."""
        fig, axes = plt.subplots(1, 2, figsize=(18, 6), facecolor='white')
        fig.suptitle('ATAC-seq Assigned Depth: RNA-called versus Other Barcodes (all chromosomes)',
                     fontsize=14, fontweight='700', y=0.98)

        prefix = 'valid_bc_all_reads'
        x = np.arange(40)

        for ax_idx, (total_metric, in_cells_metric, ylabel, title) in enumerate([
            ('total_read_pairs', f'{prefix}_total_read_pairs', 'Assigned Read Pairs', 'Barcode-assigned Pairs by Library'),
            ('total_fragments', f'{prefix}_total_frags', 'Unique Fragments', 'Unique Fragments by Library'),
        ]):
            ax = axes[ax_idx]
            total = self._get_values_for_all_libs(total_metric)
            in_cells = self._get_values_for_all_libs(in_cells_metric)
            not_in_cells = total - in_cells
            if np.any(not_in_cells < 0):
                raise ValueError(f'{in_cells_metric} exceeds {total_metric}')

            ax.bar(x, in_cells, color=IN_CELLS_COLOR, edgecolor='white',
                   linewidth=0.3, width=0.8, label='RNA-called barcodes')
            ax.bar(x, not_in_cells, bottom=in_cells,
                   color=NOT_IN_CELLS_COLOR, edgecolor='white', linewidth=0.3,
                   width=0.8, label='Other barcodes')

            ax.set_xticks(x)
            ax.set_xticklabels([str(i) for i in ALL_LIBRARIES], fontsize=7)
            ax.set_xlabel('Library', fontsize=10)
            ax.set_ylabel(ylabel, fontsize=10)
            ax.set_title(title, fontsize=12, fontweight='600')
            ax.yaxis.set_major_formatter(plt.FuncFormatter(lambda v, p: fmt_num(v, 1)))
            ax.legend(loc='upper right', fontsize=8)
            ax.set_xlim(-0.5, 39.5)

        fig.text(0.5, 0.01, 'Pairs count primary first mates, including duplicates and unmapped pairs in the barcode-assigned BAM; fragments count collapsed fragment-file rows.',
                 ha='center', fontsize=9)
        plt.tight_layout(rect=[0, 0.04, 1, 0.96])
        self._save('atac_sequencing_depth')

    # ========================================================================
    # BOXPLOTS (from plot_atac_qc_v2.py)
    # ========================================================================

    def plot_qc_boxplots(self):
        """Clean boxplot dashboard for the 8 QC metrics (RNA-filtered cells, no chrM)."""
        prefix = 'valid_bc_no_mito'
        metrics = [
            (f'{prefix}_num_cells', 'RNA-called Cells', None, 1, COLOR_COUNT),
            (f'{prefix}_frac_read_pairs', 'RNA-cell Non-chrM Pairs\n/ All Assigned Pairs', '%', 1, COLOR_PERCENT),
            (f'{prefix}_median_read_pairs_per_cell', 'Median Assigned Pairs\nper RNA Cell, no chrM', None, 1000, COLOR_DEPTH),
            (f'{prefix}_median_frags_per_cell', 'Median Unique Fragments\nper RNA Cell, no chrM', None, 1000, COLOR_DEPTH),
            ('mapping_rate', 'Mapped / All\nPrimary Read Ends', '%', 1, COLOR_RATE),
            ('duplicate_rate', 'Duplicate / All\nPrimary Read Ends', '%', 1, COLOR_RATE),
            ('mito_fraction', 'chrM / Mapped\nPrimary Read Ends', '%', 1, COLOR_PERCENT),
            (f'{prefix}_frac_frags', 'RNA-cell Non-chrM Fragments\n/ All Unique Fragments', '%', 1, COLOR_PERCENT),
        ]

        with plt.rc_context(V2_RC):
            fig, axes = plt.subplots(2, 4, figsize=(11, 6))
            axes = axes.flatten()

            for idx, (col, title, suffix, divisor, color) in enumerate(metrics):
                ax = axes[idx]

                # Gray header bar for title (mimicking facet style)
                ax.set_title(title, fontsize=9, fontweight='600',
                             bbox=dict(boxstyle='square,pad=0.3', facecolor='#e0e0e0', edgecolor='none'),
                             loc='center', y=1.0)

                if col not in self.data.columns:
                    ax.text(0.5, 0.5, 'No data', ha='center', va='center', transform=ax.transAxes)
                    ax.set_xticks([])
                    continue

                values = self.data[col].dropna() / divisor

                if len(values) == 0:
                    ax.text(0.5, 0.5, 'No data', ha='center', va='center', transform=ax.transAxes)
                    ax.set_xticks([])
                    continue

                # Clean boxplot - narrow
                ax.boxplot(values, vert=True, widths=0.4, patch_artist=True,
                           boxprops=dict(facecolor=color, edgecolor='#333333', linewidth=1, alpha=0.9),
                           whiskerprops=dict(color='#333333', linewidth=1),
                           capprops=dict(color='#333333', linewidth=1),
                           medianprops=dict(color='#1a1a1a', linewidth=1.5),
                           flierprops=dict(marker='o', markerfacecolor='#555555', markersize=4,
                                           markeredgecolor='none', alpha=0.6))

                # Clean up axes
                ax.set_xticks([])
                ax.spines['top'].set_visible(False)
                ax.spines['right'].set_visible(False)
                ax.spines['bottom'].set_visible(False)

                # Y-axis label
                if divisor == 1000:
                    ax.set_ylabel('Thousands', fontsize=8)
                elif suffix == '%':
                    ax.set_ylabel('Percent', fontsize=8)
                    padding = max(float(values.max() - values.min()) * 0.1, 0.5)
                    ax.set_ylim(max(0, float(values.min()) - padding),
                                min(100, float(values.max()) + padding))
                else:
                    ax.set_ylabel('Count', fontsize=8)
                ax.ticklabel_format(axis='y', style='plain', useOffset=False)

                # Subtle grid
                ax.yaxis.grid(True, linestyle='-', alpha=0.15, color='#666666')
                ax.set_axisbelow(True)

                # Tighten x limits to make box appear narrower
                ax.set_xlim(0.4, 1.6)

            plt.tight_layout(h_pad=1.5, w_pad=0.8)
            fig.suptitle('ATAC-seq QC: RNA-cell medians include zeros; cell-depth panels exclude chrM',
                         fontsize=11, fontweight='bold', y=1.02)

            plt.savefig(self.output_dir / 'atac_qc_boxplots.png', dpi=200, bbox_inches='tight', facecolor='white')
            plt.close()
        print("  Saved: atac_qc_boxplots.png")

    def plot_fragment_distribution_aggregated(self):
        """Mean +/- 1 SD fragment size distribution across libraries (smooth, dark blue).

        Uses the collector's saved bin edges (frag_size_bins) so sizes plot at true bp.
        """
        slice_name = 'valid_bc_no_mito'
        if not self.frag_hists or 'bins' not in self.frag_hists:
            fig, ax = plt.subplots(figsize=(12, 4.5))
            ax.text(0.5, 0.5, 'No RNA-called, non-chrM fragment-size samples',
                    ha='center', va='center', transform=ax.transAxes)
            ax.set_axis_off()
            self._save('atac_fragment_distribution')
            return

        bin_edges = np.array(self.frag_hists['bins'], dtype=float)   # left edges, e.g. 0,5,...,995
        bin_width = bin_edges[1] - bin_edges[0] if len(bin_edges) > 1 else 5.0
        bin_centers = bin_edges + bin_width / 2

        # Normalize each histogram and collect
        all_densities = []
        for lib_num in ALL_LIBRARIES:
            lib_h = self.frag_hists.get(lib_num, {})
            if slice_name not in lib_h:
                continue
            hist = np.array(lib_h[slice_name], dtype=float)
            if len(hist) == 0 or hist.sum() == 0:
                continue
            density = hist / hist.sum()
            all_densities.append(density)

        if len(all_densities) < 1:
            fig, ax = plt.subplots(figsize=(12, 4.5))
            ax.text(0.5, 0.5, 'No RNA-called, non-chrM fragment-size samples',
                    ha='center', va='center', transform=ax.transAxes)
            ax.set_axis_off()
            self._save('atac_fragment_distribution')
            return

        all_densities = np.array(all_densities)
        n_libs = len(all_densities)

        # Smooth each library first: the ribbon is the SD of the plotted curves.
        # Each library has equal weight, independent of its sequencing depth.
        smoothed = gaussian_filter1d(all_densities, sigma=2, axis=1)
        mean_smooth = np.mean(smoothed, axis=0)
        std_smooth = np.std(smoothed, axis=0)

        # Dark blue color scheme
        DARK_BLUE = '#1e3a5f'
        LIGHT_BLUE = '#6fa8dc'

        with plt.rc_context(V2_RC):
            fig, ax = plt.subplots(figsize=(12, 4.5))

            # SD ribbon (+/-1 SD) - smooth
            lower = mean_smooth - std_smooth
            upper = mean_smooth + std_smooth
            lower = np.maximum(lower, 0)  # No negative density

            ax.fill_between(bin_centers, lower, upper,
                            alpha=0.35, color=LIGHT_BLUE, label='±1 SD', linewidth=0)

            # Mean line - smooth, dark blue
            ax.plot(bin_centers, mean_smooth, color=DARK_BLUE, linewidth=2.5, label='Mean')

            # Nucleosome markers - gray dashed/dotted lines
            ax.axvline(x=147, color='#555555', linestyle='--', linewidth=1.2, alpha=0.8)
            ax.axvline(x=294, color='#555555', linestyle=':', linewidth=1.2, alpha=0.8)
            ax.axvline(x=441, color='#555555', linestyle=':', linewidth=1.2, alpha=0.6)

            # Get y limits for annotation placement
            ymax = upper.max() * 1.12
            ax.set_ylim(0, ymax)

            # Annotations at top
            ax.text(80, ymax * 0.94, 'NFR', fontsize=12, fontweight='bold', ha='center', va='top')
            ax.text(147, ymax * 0.94, 'Mono-nuc', fontsize=10, ha='center', va='top', color='#444444')
            ax.text(294, ymax * 0.94, 'Di-nuc', fontsize=10, ha='center', va='top', color='#444444')
            ax.text(441, ymax * 0.94, 'Tri-nuc', fontsize=10, ha='center', va='top', color='#555555')

            ax.set_xlabel('Fragment Size (bp)', fontsize=12)
            ax.set_ylabel(f'Fraction per {bin_width:g} bp bin', fontsize=12)
            ax.set_title(f'Fragment Size Distribution (n={n_libs} libraries, RNA-called cells, no chrM)',
                         fontsize=13, fontweight='bold')
            ax.set_xlim(bin_edges[0], bin_edges[-1] + bin_width)

            # Clean axes
            ax.spines['top'].set_visible(False)
            ax.spines['right'].set_visible(False)

            # Legend
            ax.legend(loc='upper right', framealpha=0.95, edgecolor='none', fontsize=10)

            fig.text(0.5, 0.01,
                     f'Collector reservoir samples; normalized within {bin_edges[0]:g}–{bin_edges[-1] + bin_width:g} bp. '
                     'Equal library weights; mean ± SD of smoothed curves.', ha='center', fontsize=9)
            plt.tight_layout(rect=[0, 0.04, 1, 1])
            plt.savefig(self.output_dir / 'atac_fragment_distribution.png', dpi=200, bbox_inches='tight', facecolor='white')
            plt.close()
        print("  Saved: atac_fragment_distribution.png")

    # ========================================================================
    # EXPORT & GENERATE ALL
    # ========================================================================

    def export_tsv(self):
        out = self.output_dir / 'atac_qc_summary.tsv'
        self.data.to_csv(out, sep='\t', index=False)
        print(f"  Saved: {out.name}")

    def generate_all(self):
        print("\n" + "=" * 60)
        print("Generating ATAC-seq QC Visualizations")
        print("=" * 60)

        for name, fn in [
            ('QC Dashboard', self.plot_qc_dashboard),
            ('Analysis Plots', self.plot_analysis),
            ('Sequencing Depth', self.plot_sequencing_depth),
            ('QC Boxplots', self.plot_qc_boxplots),
            ('Aggregated Fragment Distribution', self.plot_fragment_distribution_aggregated),
        ]:
            print(f"\nCreating: {name}")
            fn()

        print("\nExporting TSV...")
        self.export_tsv()
        print(f"\nAll outputs saved to: {self.output_dir.absolute()}")


# ============================================================================
# MAIN
# ============================================================================

def main():
    parser = argparse.ArgumentParser(description='ATAC-seq QC: five figures and a summary table from current QC JSONs')
    parser.add_argument('--stats-dir', '-s', required=True)
    parser.add_argument('--output-dir', '-o')
    parser.add_argument('--interactive', '-i', action='store_true')
    args = parser.parse_args()

    stats_dir = Path(args.stats_dir)
    output_dir = Path(args.output_dir) if args.output_dir else stats_dir.parent / 'atac_plots'

    print(f"Stats: {stats_dir}")
    print(f"Output: {output_dir}")

    viz = ATACQCVisualizer(stats_dir, output_dir, args.interactive)
    if viz.load_data() is None:
        print("ERROR: No data")
        return 1

    viz.generate_all()
    return 0


if __name__ == "__main__":
    exit(main())
