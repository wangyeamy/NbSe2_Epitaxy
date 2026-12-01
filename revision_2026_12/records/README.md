# DFT revision records

[Download the six displacement-array record sets](revision_qe_records.zip). The archive contains 26 original input decks, 26 original QE stdout files and 26 original QE XML files, including two unsuccessful calculations. It includes the corresponding force, work and spin summaries and selected revision analysis code. The scientific inputs, stdout and XML are byte-identical to the source records.

After extraction, run `python verify_records.py` to validate the distributed file checksums and `python read_revision_xml.py` for the XML convergence, energies and force coverage. The archive's README describes the calculation groups, coverage limits and local-path substitutions in ancillary material. Its per-file manifest distinguishes distributed and original hashes.

Archive SHA-256: `22f2d7fbabe939e86d1fcb975138191eb5781a165ff681596bd3517dbe263090`
