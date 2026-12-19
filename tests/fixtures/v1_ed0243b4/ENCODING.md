# v1 ed0243b4 emergence-overlay oracle fixtures

Regenerate with: `python scripts/extract_v1_ed0243b4_overlay.py`
Check with: `python scripts/extract_v1_ed0243b4_overlay.py --check`
(Reads the official v1 sources at tip ed0243b479699a7dec29477997980653acd98de4
and base ba6e48c225ff25314a205315f77aa2a36901b204 via `git show`/`git diff`/
`git merge-base`/`git rev-list`; the strict fast-forward ancestry, the six-
commit inventory, and the five-file range scope are proven at run time.)

This is an OVERLAY on the whole official parameter surface: exactly 312
`bacteria_*_mechanism_*_emergence_rate` cells change across the range, and
the unchanged complement is proven at run time by (a) the five-file range
scope and (b) the parse-level proof that every changed `src/config.rs` line
is an emergence-rate literal assignment. The v3-side unchanged complement is
additionally proven by the zero-drift comparison of v3's emergence cells
against the ba6e48c base values recorded in the extraction worklog.

## Global encoding rules

- UTF-8, LF (`\n`) line endings; every file ends with exactly one trailing LF.
- TSV: single header row, then data rows, columns TAB-separated.
- `*_decimal` columns: the exact source token (e.g. `0.000_05`).
- `*_bits_hex` values: 16 lowercase hex characters = the 8 IEEE-754 binary64
  bytes in big-endian order (`struct.pack('>d', value).hex()`).
- Axis order: `BACTERIA_LIST` order and `ResistanceMechanism::all()` order,
  proven byte-identical between the two endpoints.

## Files

- `emergence_overlay.tsv` — 312 rows `bacteria_index, bacteria,
  mechanism_index, mechanism, old_decimal, new_decimal, old_bits_hex,
  new_bits_hex`, sorted by key. Old values are the ba6e48c (base) cell
  contents; new values are the ed0243b4 cell contents.
- `SOURCE_IDENTITIES.sha256` — base/tip commit and tree identities, the six
  pinned range commits, both endpoints' `src/config.rs`,
  `src/simulation/population.rs`, `src/rules/mod.rs`, and
  `src/bin/dump_parameter_appendix.rs` blob identities.
- `EXPECTED_HASHES.json` — `{tip_commit, base_commit, range_commits,
  canonical_overlay_sha256, counts, per_commit, host_count_witness,
  comment_change, pneumococcal_baseline}`: the deterministic overlay
  fingerprint and every proven count (312 cells; 19-group inventory; Q32
  changed 300 / saturated-unchanged 12 / zero-to-positive 9; zero raw
  zero-crossings; zero status transitions; raw-positive narrow-spectrum
  hosts 8 -> 8 (the upstream raw-evaluated test's 7 -> 8 assertion change
  repairs a stale base expectation) versus Q32-positive hosts 7 -> 8 (the
  genuine compiled transition); one comment change; the pinned
  pneumococcal value -12.25).
- `MANIFEST.sha256` — `file:<name>` raw-byte hashes of every managed file
  plus `canonical:emergence_overlay`, the SHA-256 of the canonical overlay
  byte string (`bacteria_index<TAB>mechanism_index<TAB>old_bits_hex<TAB>
  new_bits_hex` rows joined with `\n`, no trailing newline).

`--check` compares the would-be bytes of all five files against disk and
closes the directory: exactly the managed regular-file set may exist, with
"regular" tested without following symlinks. Missing files, extra files,
non-regular entries (including symlinks to regular files), CRLF, BOM, or
any other byte drift are rejected; unmanaged files are reported, never
deleted.
