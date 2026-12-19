# v1 ed0243b4 activity-projection oracle fixtures

Regenerate with: `python scripts/extract_v1_activity_projection_ed0243b4.py`
Check with: `python scripts/extract_v1_activity_projection_ed0243b4.py --check`
(Reads the read-only official-v1 checkout and verifies the HEAD commit/tree and
every source blob against pinned identities at run time.)

## Global encoding rules

- UTF-8, LF (`\n`) line endings; every file ends with exactly one trailing LF.
- TSV: single header row, then data rows, columns TAB-separated.
- `penetration_decimal` columns: the exact source token (e.g. `0.15`, `1.0`).
- `penetration_bits_hex` values: 16 lowercase hex characters = the 8 IEEE-754
  binary64 bytes in big-endian order (`struct.pack('>d', value).hex()`).
- Axis order: syndrome index 0..10 (`none` first), row-major, then drug
  index 0..61 in `DRUG_SHORT_NAMES` order. Roster order is part of the
  contract.

## Files

- `penetration.tsv` — 682 rows `syndrome_index, syndrome, drug_index, drug,
  penetration_decimal, penetration_bits_hex`, row-major syndrome-major then
  drug. Every cell is the compiled `SyndromeParameters::drug_penetration`
  value: all-`1.0` base plus `initialize_drug_penetration_defaults`
  assignments in exact source order (zero map override keys at this
  revision).
- `formula_slices.md` — the two blob-verified verbatim formula slices (the
  D16 stored-numerator write and the applied-activity observation), each
  bounded by whole-file-unique anchors, with their normalized forms and the
  source-validated exact-anchor operation-order lists.
- `SOURCE_IDENTITIES.sha256` — HEAD commit/tree and the four source blob
  identities.
- `EXPECTED_HASHES.json` — `{commit, tree, blobs, dimensions, roster hashes,
  table canonical hash, formula normalized hashes, source-validated
  operation-order hashes, override surface counts (template/concrete/
  consumer), override key count, defaults statement count}`.
- `MANIFEST.sha256` — `file:<name>` raw-byte hashes of every managed file
  plus `canonical:penetration_table`, the SHA-256 of the canonical cell
  byte string (`syndrome_index<TAB>drug_index<TAB>penetration_bits_hex`
  rows joined with `\n`, no trailing newline).

`--check` compares the would-be bytes of all managed files against disk and
closes the directory: exactly the managed regular-file set may exist, with
"regular" tested without following symlinks. Missing files, extra files,
non-regular entries, CRLF, BOM, or any other byte drift are rejected;
unmanaged files are reported, never deleted.
