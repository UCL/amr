# v1 adopted-basis resistance-substrate oracle fixtures (commit 775ab76, EQ-01 P2)

These two surfaces are the EQ-01 P2 adopted-basis oracle: the original team's
current model-read settings at upstream tip
775ab76dd86b0d9331a922f98ee532a0e49605e6, adopted as a whole by the P2 package.
The input map feeding them is proven byte-identical to upstream 775ab76's
canonical matched-baseline artifact by the K3-049 probe (artifact SHA-256
3fdd0d4b1418236f8cea7c079b4ce7f250c9f72c8db2664e15f0c6ab136c2385 on both
sides). The c2e312/ba6e48c/ed0243b4 fixtures in the sibling directories remain
the immutable historical-lineage record; nothing here replaces or edits them.

Generation: computed two independent ways and required to be byte-identical:
(a) the v3 typed store / ParameterKeyCache surfaces dumped from the adopted
build on VM230 (release, native-c-kernels), and (b) an independent stdlib
Python recomputation from the parsed sources (rosters, host masks, static
route table, potency gate) and the adopted runtime map. The same Python port
reproduces the historical v1_c2e312 fixtures byte-for-byte.

## Encoding rules (same contract as v1_c2e312/ENCODING.md)

- UTF-8, LF line endings; every file ends with exactly one trailing LF.
- TSV: single header row, then data rows, TAB-separated columns.
- `potency_decimal`: Python `repr()` of the IEEE-754 binary64 value.
- `potency_bits_hex`: 16 lowercase hex chars = the 8 binary64 bytes, big-endian.
- `applicability_cube.bin.txt`: 46*42 = 1932 lines `m_idx<TAB>b_idx<TAB>62-char
  0/1 string` (mechanism-major, then bacteria, then drug), then one final line
  `total_applicable <N>`. Cell = `ParameterKeyCache::mechanism_applicable`:
  host_eligible AND static_route AND NOT(potency < 0.15) (no applies_to
  overrides exist in the adopted map).
- `potency.tsv`: 2604 rows, bacteria-major then drug; the simulation-facing
  value (raw adopted value clamped to [0,1] as `DrugBacteriaMatrix::from_map`).
