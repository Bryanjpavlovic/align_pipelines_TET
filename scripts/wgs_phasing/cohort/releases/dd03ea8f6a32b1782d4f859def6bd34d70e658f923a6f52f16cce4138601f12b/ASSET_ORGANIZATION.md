# Phasing assets on BeeGFS

Use the session wrapper from any one of the four sessions. Each command operates on the same resource tree. Run `inventory` to review the current cluster, `promote` to publish the verified inputs, or `organize` to publish them and relocate eligible legacy directories. For a new four-session run, run `organize` once before the four `plan` or `launch` commands so new requests use the published paths. Existing frozen runs continue to use their recorded requests. The raw Wray BAM and FASTQ trees under `reads/GenomeSequencing/Wraylab` retain their paths.

| Location under `/mnt/beegfs/genomes_annotations/Tet_panel_Phasing` | Contents |
|---|---|
| `resources/alignments/<species>/<donor>/<unit>` | Accepted mapped WGS or Hi-C, index and original source receipt |
| `resources/held_alignments` | Three source units with unresolved specimen identity, kept outside usable inputs |
| `resources/references/<species>` | Qualified reference sequence, index and manifest |
| `resources/panels/human` and `resources/panels/chimp` | Native population resources, map files and source metadata. Chimp and Clint metadata have a portable version alongside the original |
| `resources/assemblies/JOS3C1/qualified_r10` | Qualified orangutan calls, callable and phase masks, indexes and source bundle |
| `resources/assemblies/C6007/haplotypes` | The delivered Clint assemblies and receipt |
| `resources/public_sources/{assemblies,fusion_donors}` | Intact legacy public collections after relocation. Individual sample/assay assignments still come from the cohort manifest |
| `inventory/resources.tsv`, `directories.tsv`, `organization.json` | What exists, which groups were published, what moved, and reasons for any holds |
| `inventory/asset_map.json` | Verified source-to-canonical paths used by new session requests |

Promotion checks grouped inputs, reported file sizes and available pinned digests. It publishes each group with one directory rename. Large files retain the source inode through same-filesystem hard links. New panel metadata uses the canonical paths. A missing or conflicting group gets its own hold and other groups proceed.

Organization retains the four prototype session workspaces under `/mnt/beegfs/home/b/WGS_Phasing_Finalization`. It moves eligible session directories from the resource root into `WGS_Phasing_Finalization/archive/from_resource_root/SessionNN` and completed Wray control folders into `WGS_Phasing_Finalization/archive/wray/`. It keeps the original directory names as compatibility symlinks. An existing production state that embeds the old path defers relocation of that directory, including completed states whose receipts can depend on resolved path names. A matching queued project job or unavailable scheduler defers directory moves. Directories with unfinished outputs, unsafe relative links, or unclassified prototype contents are listed for review. Approved resources in those directories can still be promoted.

The organizer records each move with the source inode before it starts. If it stops between a directory rename and creation of the compatibility link, run `organize` again to restore the legacy name. A destination conflict or cross-filesystem operation produces a hold. The reports show which directories were physically relocated and which remain at their original paths. Existing prepared WGS and family data under external project roots are read or hard-linked in place.
