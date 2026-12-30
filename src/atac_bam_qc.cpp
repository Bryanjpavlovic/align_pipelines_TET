// Sequential ATAC BAM counters; Python combines these with the RNA cell roster.
#include <htslib/hts.h>
#include <htslib/sam.h>

#include <cstdint>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <string>
#include <unordered_map>

namespace {

const char* const VERSION = "1.0.0";

struct BarcodeCounts {
    uint64_t reads = 0;
    uint64_t reads_no_mito = 0;
    uint64_t pairs = 0;
    uint64_t pairs_no_mito = 0;
};

void usage(std::ostream& out) {
    out << "Usage: atac_bam_qc --bam FILE [--threads N]\n"
        << "  --threads counts all threads, including the main reader (default 1).\n"
        << "  --version prints the helper version.\n";
}

int run(int argc, char** argv) {
    std::string bam_path;
    int threads = 1;
    for (int i = 1; i < argc; ++i) {
        const std::string arg = argv[i];
        if (arg == "--version") {
            std::cout << "atac_bam_qc " << VERSION << '\n';
            return 0;
        }
        if (arg == "--help" || arg == "-h") {
            usage(std::cout);
            return 0;
        }
        if ((arg == "--bam" || arg == "--threads") && i + 1 < argc) {
            const std::string value = argv[++i];
            if (arg == "--bam") {
                bam_path = value;
            } else {
                size_t consumed = 0;
                threads = std::stoi(value, &consumed);
                if (threads < 1 || consumed != value.size())
                    throw std::runtime_error("--threads must be a positive integer");
            }
        } else {
            throw std::runtime_error("Unknown or incomplete option: " + arg);
        }
    }
    if (bam_path.empty())
        throw std::runtime_error("--bam is required");

    std::unique_ptr<samFile, decltype(&hts_close)> input(sam_open(bam_path.c_str(), "rb"), hts_close);
    if (!input)
        throw std::runtime_error("Cannot open BAM: " + bam_path);
    if (hts_get_format(input.get())->format != bam)
        throw std::runtime_error("Input must be BAM: " + bam_path);
    // HTSlib BGZF uses one I/O thread in addition to its worker pool and caller.
    if (threads > 2 && hts_set_threads(input.get(), threads - 2) != 0)
        throw std::runtime_error("Cannot initialize BAM decompression threads");
    std::unique_ptr<sam_hdr_t, decltype(&sam_hdr_destroy)> header(sam_hdr_read(input.get()), sam_hdr_destroy);
    std::unique_ptr<bam1_t, decltype(&bam_destroy1)> record(bam_init1(), bam_destroy1);
    if (!header || !record)
        throw std::runtime_error("Cannot initialize BAM reader: " + bam_path);
    const int mito_tid = sam_hdr_name2tid(header.get(), "chrM");

    uint64_t total_reads = 0, mapped_reads = 0, duplicate_reads = 0, mito_reads = 0;
    uint64_t total_pairs = 0, mapped_pairs = 0, mito_pairs = 0, nonprimary = 0;
    std::unordered_map<std::string, BarcodeCounts> barcodes;
    std::string barcode;
    int status;
    while ((status = sam_read1(input.get(), header.get(), record.get())) >= 0) {
        const uint16_t flag = record->core.flag;
        if (flag & (BAM_FSECONDARY | BAM_FSUPPLEMENTARY)) {
            ++nonprimary;
            continue;
        }
        ++total_reads;
        if (!(flag & BAM_FUNMAP)) ++mapped_reads;
        if (flag & BAM_FDUP) ++duplicate_reads;
        const bool is_mito = !(flag & BAM_FUNMAP) && mito_tid >= 0 && record->core.tid == mito_tid;
        if (is_mito) ++mito_reads;

        BarcodeCounts* counts = nullptr;
        const uint8_t* tag = bam_aux_get(record.get(), "CB");
        const char* cb = tag && *tag == 'Z' ? bam_aux2Z(tag) : nullptr;
        if (cb && *cb) {
            barcode.assign(cb);
            counts = &barcodes[barcode];
            ++counts->reads;
            if (!is_mito) ++counts->reads_no_mito;
        }

        // One primary first-mate record represents a pair, including duplicates
        // and wholly unmapped pairs. A mitochondrial mapped mate excludes it.
        if ((flag & BAM_FPAIRED) && (flag & BAM_FREAD1)) {
            ++total_pairs;
            if (!(flag & BAM_FUNMAP) || !(flag & BAM_FMUNMAP)) ++mapped_pairs;
            const bool pair_is_mito = is_mito ||
                (!(flag & BAM_FMUNMAP) && mito_tid >= 0 && record->core.mtid == mito_tid);
            if (pair_is_mito) ++mito_pairs;
            if (counts) {
                ++counts->pairs;
                if (!pair_is_mito) ++counts->pairs_no_mito;
            }
        }
    }
    if (status < -1)
        throw std::runtime_error("Error reading BAM: " + bam_path);
    if (sam_close(input.release()) != 0)
        throw std::runtime_error("Error closing BAM: " + bam_path);

    // Versioned compact protocol, independent of per-cell summary definitions.
    std::cout << "ATAC_BAM_QC\t1\n"
              << "totals\t" << total_reads << '\t' << mapped_reads << '\t'
              << duplicate_reads << '\t' << mito_reads << '\t' << total_pairs << '\t'
              << mapped_pairs << '\t' << mito_pairs << '\t' << nonprimary << '\n';
    for (const auto& entry : barcodes) {
        const BarcodeCounts& c = entry.second;
        std::cout << "barcode\t" << entry.first << '\t' << c.reads << '\t'
                  << c.reads_no_mito << '\t' << c.pairs << '\t' << c.pairs_no_mito << '\n';
    }
    std::cout.flush();
    if (!std::cout)
        throw std::runtime_error("Error writing BAM counters");
    return 0;
}

} // namespace

int main(int argc, char** argv) {
    try {
        return run(argc, argv);
    } catch (const std::exception& error) {
        std::cerr << "atac_bam_qc: " << error.what() << '\n';
        return 1;
    }
}
