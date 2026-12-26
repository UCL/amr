<a name="checking-the-v3-syndrome-table"></a>

# Checking the AMR syndrome table

This record compares the [published table](../model_description/v3/MODEL_DESCRIPTION.md#41-syndrome-assignment)
with the weights in the [source code](../src/engine_v3/syndrome.rs).
It covers the transcription and order of the weights. It does not evaluate
their clinical validity.

## Published rule

`model_description/v3/MODEL_DESCRIPTION.md` §4.1 publishes all 42 current catalogue rows. Each ordered integer pair in `src/engine_v3/syndrome.rs::syndrome_distribution` is a raw weight and, because each row totals 100, the same number in percent. Sampling maps a uniform `u64` draw to a roll in `[0, 99]` and selects the first cumulative weight strictly greater than the roll. Omitted syndrome cells are zero.

Every key in `src/simulation/population.rs::BACTERIA_LIST` has an explicit source row. The unmatched-name fallback is the ordered sequence `(1,10)` through `(10,10)`; it is unreachable for the current catalogue. Syndrome `0` means no active syndrome and is outside the presentation distribution. Display order within each published row preserves source order.

The following table maps the published labels to their source identifiers.

| Publication label | Source identifier |
|---|---|
| *S. aureus* | `staphylococcus_aureus` |
| *S. pneumoniae* | `streptococcus_pneumoniae` |
| *S. pyogenes* | `streptococcus_pyogenes` |
| *S. agalactiae* | `streptococcus_agalactiae` |
| *E. faecalis* | `enterococcus_faecalis` |
| *E. faecium* | `enterococcus_faecium` |
| *E. coli* | `escherichia_coli` |
| *K. pneumoniae* | `klebsiella_pneumoniae` |
| *Enterobacter* spp. | `enterobacter_spp.` |
| *E. cloacae* | `enterobacter_cloacae` |
| *Citrobacter* spp. | `citrobacter_spp.` |
| *Serratia* spp. | `serratia_spp.` |
| *Proteus* spp. | `proteus_spp.` |
| *Morganella* spp. | `morganella_spp.` |
| *Providencia stuartii* | `p_stuartii` |
| *P. aeruginosa* | `pseudomonas_aeruginosa` |
| *A. baumannii* | `acinetobacter_baumannii` |
| *S. maltophilia* | `stenotrophomonas_maltophilia` |
| *S. epidermidis* | `staphylococcus_epidermidis` |
| *S. Typhi* | `salmonella_enterica_serovar_typhi` |
| *S. Paratyphi A* | `salmonella_enterica_serovar_paratyphi_a` |
| invasive non-typhoidal *Salmonella* spp. | `invasive_non-typhoidal_salmonella_spp.` |
| *Shigella* spp. | `shigella_spp.` |
| *V. cholerae* | `vibrio_cholerae` |
| *C. jejuni* | `campylobacter_jejuni` |
| *Y. enterocolitica* | `yersinia_enterocolitica` |
| *C. difficile* | `clostridioides_difficile` |
| *N. gonorrhoeae* | `neisseria_gonorrhoeae` |
| *C. trachomatis* | `chlamydia_trachomatis` |
| *M. genitalium* | `mycoplasma_genitalium` |
| *T. pallidum* | `treponema_pallidum` |
| *H. influenzae* | `haemophilus_influenzae` |
| *M. catarrhalis* | `moraxella_catarrhalis` |
| *N. meningitidis* | `neisseria_meningitidis` |
| *B. pertussis* | `bordetella_pertussis` |
| *H. pylori* | `helicobacter_pylori` |
| *B. fragilis* | `bacteroides_fragilis` |
| MDR *M. tuberculosis* | `mdr_mycobacterium_tuberculosis` |
| *L. monocytogenes* | `listeria_monocytogenes` |
| *M. pneumoniae* | `mycoplasma_pneumoniae` |
| *L. pneumophila* | `legionella_pneumophila` |
| *B. cepacia* complex | `burkholderia_cepacia_complex` |

## Source and verification

The working parent was `a398aa6abf16d2bf8e6331f82f5f27fe94c8f212`. The unchanged primary source blobs are:

- `src/engine_v3/syndrome.rs`: Git blob `1d51437c3d59c04a913c8d9e6bdf91040a09374b`, raw SHA-256 `5adb9add8773800f205d832c27ea5a19e9f0875187d10eaaf424269bc676d798`.
- `src/simulation/population.rs`: Git blob `aff5261a8ba6ed2040b470dd3966bcb6b2d3cdeb`, raw SHA-256 `ad43d8a2967df3d66365b19e012a9d5108a60e734d84c306808629b70915d220`.

The syndrome source file is unchanged since the audited revision
`d937d9425d966a0aa89a2352e64f51b537cec8e6`. The independently reviewed
comparison with the saved official snapshot of the earlier engine
(`61d0b0d00d44803ee2b5566c59cc05a637d2ba90`) therefore still applies.
All 220 pairs matched in both value and order at whole-percentage precision
(210 named-row pairs plus 10 fallback pairs). The review compared source
files only. It did not establish the scientific validity of the weights or
whether the earlier and current code draw the same sequence of random numbers.

The source comparison covered 42 rows, 210 ordered entries and all ten
fallback entries. Each named row summed to 100. The earlier review corrected
the display order for *S. Paratyphi A*, *N. gonorrhoeae* and *T. pallidum*.

For a new revision, compare every named row with the ordered weights in
`syndrome_distribution`. Check the catalogue keys, cumulative weights,
fallback and label mapping separately. Preserve the original order when
presenting the table.
