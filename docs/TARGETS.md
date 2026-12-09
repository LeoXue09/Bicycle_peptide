# Target profiles

The study targets PSMA and FAP, the protein targeted by fibroblast activation protein inhibitors (FAPI).

| Profile | Structure | Selected receptor residues | Hotspots |
|---|---|---|---|
| PSMA | 3D7H, chain A | 55–653 and 656–750 | 517, 519, 534, 536, 545, 546, 552, 553 |
| FAP | 6Y0F, chain A | 37–757 | 123, 203, 204, 624, 625, 650, 656, 660, 704, 705, 734 |

Each `*.target.json` defines chain, resolved ranges and hotspot IDs. Check the actual input coordinate file against those requested ranges. Preparation fails when a requested residue is absent, so missing regions must be handled explicitly.

`psma.rfdiffusion.example.json` and `fap.rfdiffusion.example.json` are editable starter configurations with a 10-residue binder. Choose peptide length, cysteine positions, guide scale, design count and seed index for each experiment. The geometry and sequence-screening commands use a default minimum peptide length of 8.

Target-specific ranking templates use the hotspot numbers above. Set the interface column and residue map for the actual prediction output, then mark the mapping verified. Each target's population is ranked independently unless an explicit study protocol specifies pooling.

Both target campaigns use ZBR, the [PDB component for 1,3,5-tris(bromomethyl)benzene (TBMB)](https://www.rcsb.org/ligand/ZBR). The shared `configs/linker.example.json` identifies the three benzylic carbons (C7, C8 and C9). The study products join the three cysteine side chains through the staple and retain free peptide termini. See the [runbook](RUNBOOK.md#4-build-covalent-prediction-tasks) for backend validation.
