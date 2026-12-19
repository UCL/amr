# v1 resistance-substrate oracle fixtures (commit c2e312)

Regenerate with: `python scripts/extract_v1_resistance_substrate_c2e312.py`
(Reads the official v1 sources at tip c2e3122816321a9147434d1400e11896f3c4252a
and its direct parent 13e99a3f3d0f352b0ce3c3f0845f3c4eef3d56ce via `git show`;
the ancestry TIP^ == DIRECT_PARENT is proven at run time. The previous frozen
substrate 54513895b1f31728f79256e1064a02b8309efadc is a distinct third
identity whose one narrow continuity check is executed Rust-side against the
committed v1_54513895 fixture manifest — never the direct parent.)

## Global encoding rules

- UTF-8, LF (`\n`) line endings; every file ends with exactly one trailing LF.
- TSV files: single header row, then data rows, columns TAB-separated.
- `*_decimal` columns: Python `repr()` of the IEEE-754 binary64 value
  (shortest round-trip decimal), e.g. `0.1`, `0.55`, `1.0`.
- `*_bits_hex` values: 16 lowercase hex characters = the 8 IEEE-754 binary64
  bytes in big-endian order (`struct.pack('>d', value).hex()`).
- 0/1 mask strings: one character per slot, `1` = true/set, `0` = false/clear.
- Mechanism order everywhere: `ResistanceMechanism::all()` order at tip
  (= row order of `mechanisms.tsv`). Bacteria order: `BACTERIA_LIST` order at tip.
  Drug order: `DRUG_SHORT_NAMES` order at tip. Drug-class order: `DrugClass::all()`
  order at tip (index = `DrugClass::index()`).

## Files

- `mechanisms.tsv` — 46 rows. `index_at_13e99a3` = index in the direct
  parent's `ResistanceMechanism::all()`, matched by enum name; `NEW` if the
  mechanism did not exist at 13e99a3.
- `bacteria.tsv` — 42 rows.
- `drugs.tsv` — 62 rows. `class_name` = `DrugClass::as_str()` config suffix.
- `host_mask.tsv` — 42 rows; `mechanism_mask_46` = 46-char 0/1 string,
  `bacterium_mechanism_host_is_eligible(bacteria_idx, mechanism)` at tip
  (group mask AND-ed with the exact-host override arms).
- `mechanism_drug_routes.tsv` — one row per (mechanism, drug) where the static
  route from `mechanism_applies_to_drug` (tip rules/mod.rs; before the potency
  gate, no config overrides exist at tip) can apply in at least one host.
  `enhancement_*` = class-resolved enhancement multiplier for that drug's class.
- `applicability_cube.bin.txt` — 46*42 = 1932 lines `m_idx<TAB>b_idx<TAB>62-char
  0/1 string` (row-major m-major, then b, then d), then one final line
  `total_applicable 5535`. Cell = tip `ParameterKeyCache::mechanism_applicable`:
  host_eligible AND static_route (with applies_to overrides; none exist at tip)
  AND NOT(potency < 0.15 AND no explicit override).
- `potency.tsv` — 2604 rows, row-major bacteria-major then drug.
  `potency_*` = simulation-facing value (raw config value clamped to [0,1] exactly
  as `DrugBacteriaMatrix::from_map` does); bit-identical to tip
  `data/model_potency_matrix.csv`.
- `potency_diff_13e99a3_c2e312.tsv` — header only: zero cells, because the
  clamped 2,604-cell potency surface is byte-identical between the direct
  parent 13e99a3 and the tip c2e312 (no direct-parent potency delta).
- `emergence_grid.tsv` — 1932 rows, row-major bacteria-major then mechanism.
- `enhancement.tsv` — 46 rows. `enhancement_bits_hex_by_class_39` = 39
  comma-separated bits-hex values in DrugClass order, resolved exactly as tip
  `ResistanceMechanismParameters::from_map` (per-class key overrides the legacy
  `resistance_mechanism_{m}_enhancement_multiplier` fallback, default 0.0).
- `environmental_floors.tsv` — every `bacteria_{b}_mechanism_{m}_environmental_floor`
  (base) and `..._before_YYYY` (era) key present at tip, sorted by key.
- `config_keys_active.tsv` — lexicographically sorted active resistance-substrate
  config keys (potency, initiation_multiplier incl. era variants, emergence,
  floors, enhancement/reversion, applies_to overrides, 7 substrate globals,
  and the 5 RUN_PATHWAY_* runtime pathway-control keys parsed from the const
  definitions in config.rs), one key per line, no header.
- `config_keys_retired.tsv` — key names asserted absent by tip
  tests/config_invariants.rs retired-key tests (`exact_key` = full key asserted
  absent from PARAMETERS; `substring` = substring asserted absent from PARAMETERS
  keys and from the config.rs text).
- `pathway_controls.tsv` — 5 rows, one per RUN_PATHWAY_* runtime sensitivity
  hook. `key` is the exact config-key string parsed from the
  `pub const ...: &str = "..."` definition (not hard-coded); `neutral_default`
  is the literal value of its PARAMETERS insert (1.0); `read_site_*` records
  the single `get_global_param(CONST).unwrap_or(1.0)` read site in tip
  src/rules/mod.rs (1-based line number + stripped line text). The extractor
  fails if any const is missing, if a default is not the literal 1.0, or if a
  read site is missing/ambiguous.
- `derived_status.tsv` — 1932 `status` rows + 126 `mask` rows.
  `status` rows: `status<TAB>bacteria<TAB>mechanism<TAB>STATUS` row-major
  bacteria-major then mechanism, where STATUS is the tip
  `BacteriaMechanismStatuses::from_emergence` value computed with the same
  rules: `ExcludedHost` if not host-eligible, else `DeNovo` if the emergence
  rate > 0.0, else `HgtOnly` if `mechanism_is_hgt_transferable`, else
  `EligibleNoDeNovo`. `mask` rows: `mask<TAB>bacteria<TAB>MASK<TAB>HEX16`,
  three per bacterium in the order `host_eligible`, `de_novo`,
  `hgt_recipient`; HEX16 = the per-bacterium u64 mask as 16 lowercase
  zero-padded hex digits, bit i = mechanism index i (1 << i). Bits:
  `host_eligible` = status != ExcludedHost; `de_novo` = status == DeNovo;
  `hgt_recipient` = host-eligible AND hgt-transferable.
- `SOURCE_IDENTITIES.sha256` — official source identities: `commit:tip` and
  `commit:direct_parent` lines, then `tree:tip` and `tree:direct_parent` lines
  (`git rev-parse <commit>^{tree}`), then one `blob:<commit>:<path>` line per
  parsed source file with its git blob SHA-1 (`git rev-parse <commit>:<path>`).
  Every fetch through `git show` is verified at run time: the fetched bytes
  must reproduce the blob id (sha1 of `b"blob " + len + b"\0" + content`).
- `EXPECTED_HASHES.json` — JSON object `{tip_commit, direct_parent_commit,
  previous_frozen_substrate_commit, canonical_hashes, counts, deltas}`
  holding the official commit identities, the canonical substrate hashes,
  the dimension counts, and the mechanically computed direct-parent -> tip
  delta inventory (AMR-K3-013-C2: 487 value changes = 478 emergence + 9
  enhancement; active keys 7,833 -> 7,834 with exactly one added and zero
  removed; 12 removed commented/dead insertion remnants tracked separately;
  route pairs 361 -> 358; applicability 5,585 -> 5,535; zero potency cells),
  structured so a Rust test can read it. A hand-reviewed COPY of these
  values is pinned into the Rust oracle
  test; this file is the generator output for that copy.
- `MANIFEST.sha256` — see below.

## MANIFEST.sha256 line formats

- `<sha256>  file:<name>` — SHA-256 of the exact bytes of the fixture file.
- `<sha256>  canonical:<name>` — SHA-256 of a canonical substrate byte string
  (UTF-8, LF), defined as:
  - `canonical:mechanism_names` — the 46 config names in mechanism order,
    joined with `\n` (no trailing newline).
  - `canonical:host_mask_rows` — the 42 host-mask 0/1 rows (bacteria order,
    46 chars each), joined with `\n` (no trailing newline). Same bytes as the
    `mechanism_mask_46` column of `host_mask.tsv`.
  - `canonical:mechanism_drug_effect_surface` — 46 rows (mechanism order) of 62
    comma-separated bits-hex cells (drug order); cell = class-resolved
    enhancement where a static route exists in >=1 host, else bits-hex of 0.0;
    rows joined with `\n` (no trailing newline).
  - `canonical:potency_surface` — all 2604 potency cells as bits-hex, row-major
    bacteria-major then drug, joined with `\n` (no trailing newline).
  - `canonical:config_keys_active` — the sorted active key set joined with `\n`
    (no trailing newline); identical to `config_keys_active.tsv` minus its
    trailing LF.
  - `canonical:applicability_cube` — the 1932 cube rows (62-char 0/1 strings,
    row-major m-major then b) joined with `\n` (no trailing newline);
    identical to `applicability_cube.bin.txt` minus the index prefixes and the
    `total_applicable` line.
  - `canonical:derived_status_masks` — 126 rows: for each bacterium (42, in
    BACTERIA_LIST order) three u64 masks in the fixed order `host_eligible`,
    `de_novo`, `hgt_recipient`, each rendered as 16 lowercase zero-padded hex
    digits (bit i = mechanism index i, value 1 << i), rows joined with `\n`
    (no trailing newline). Identical bytes to the HEX16 column of the `mask`
    rows of `derived_status.tsv`.
- `<n>  count:<name>` — decimal counts of the main substrate dimensions.

## Mutation checks (planned Rust-side negative tests)

The Rust oracle test pins a hand-reviewed copy of EXPECTED_HASHES.json and
recomputes each canonical byte string from the engine's own data structures.
To prove the comparison is load-bearing (extractor-independent), the Rust
test suite must include these negative tests, each of which MUST FAIL the
hash comparison:

- flip exactly one bit of one host-mask row (host_mask_rows,
  derived_status_masks change);
- drop exactly one mechanism from the mechanism name list (mechanism_names
  changes);
- change exactly one potency cell by one ULP (potency_surface changes);
- introduce a one-character typo in exactly one key of the active-key set
  (config_keys_active changes);
- reorder two adjacent mechanism names (mechanism_names changes);
- change exactly one applicability-cube bit (applicability_cube changes);
- change exactly one derived-status cell, e.g. DeNovo -> HgtOnly
  (derived_status_masks changes).
