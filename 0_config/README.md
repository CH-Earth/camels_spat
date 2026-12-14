# Configuration file
The `config.txt` file in this folder contains high-level workflow decisions. This prevents needing to hard-code such decisions (like, for example, file paths) in the remainder of the code and this in turns leads to more efficient reproducibility.

The file contains a brief explanation of its own structure.

The South America discharge workflow uses `discharge_south_america.json`.
Its paths are relative to the repository root and direct generated files to
the sibling `processing_data/` directory. The legacy `config.txt` still
describes the original North America processing stages. See
`../6_flow_data/south_america/README.md` before running either workflow.
