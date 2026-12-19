# v1 ba6e48c emergence-overlay oracle fixtures

Regenerate with: `python scripts/extract_v1_ba6e48c_overlay.py`
(Reads the official v1 sources at tip ba6e48c225ff25314a205315f77aa2a36901b204
and its direct parent c2e3122816321a9147434d1400e11896f3c4252a via
`git show`/`git diff`; the ancestry TIP^ == DIRECT_PARENT and the exact
one-file 80/80 diff scope are proven at run time.)

This is an OVERLAY on the full `tests/fixtures/v1_c2e312/` substrate: only 80
`bacteria_*_mechanism_*_emergence_rate` cells changed upstream, so the
unchanged complement is proven by the one-file upstream Git diff plus the
c2e312 base oracle, never duplicated here.

## Global encoding rules

- UTF-8, LF (`\n`) line endings; every file ends with exactly one trailing LF.
- TSV: single header row, then data rows, columns TAB-separated.
- `*_decimal` columns: the exact source token (e.g. `0.000_000_000_03`).
- `*_bits_hex` values: 16 lowercase hex characters = the 8 IEEE-754 binary64
  bytes in big-endian order (`struct.pack('>d', value).hex()`).
- Axis order: `BACTERIA_LIST` order and `ResistanceMechanism::all()` order at
  the tip (identical to c2e312; the extractor fails otherwise).

## Files

- `emergence_overlay.tsv` — 80 rows `bacteria_index, bacteria,
  mechanism_index, mechanism, old_decimal, new_decimal, old_bits_hex,
  new_bits_hex`, sorted by key. Old values are the c2e312 (base) cell
  contents; new values are the ba6e48c cell contents.
- `SOURCE_IDENTITIES.sha256` — tip/direct-parent commit and tree identities,
  both `src/config.rs` blob identities, the tip `src/simulation/population.rs`
  blob identity, and the source bundle SHA-256.
- `EXPECTED_HASHES.json` — `{tip_commit, direct_parent_commit, bundle_sha256,
  canonical_overlay_sha256, counts, status_transition}`: the deterministic
  overlay fingerprint and the proven counts (80 cells; group inventory;
  Q32 changed 77 / saturated-unchanged 3 / zero-to-positive 7; one
  HgtOnly->DeNovo transition with old/new de-novo masks).
- `MANIFEST.sha256` — `file:<name>` raw-byte hashes of every managed file
  plus `canonical:emergence_overlay`, the SHA-256 of the canonical overlay
  byte string (`bacteria_index<TAB>mechanism_index<TAB>old_bits_hex<TAB>
  new_bits_hex` rows joined with `\n`, no trailing newline).
