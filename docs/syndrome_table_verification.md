<a name="checking-the-v3-syndrome-table"></a>

# Checking the V3 syndrome table

The [published table](../model_description/v3/MODEL_DESCRIPTION.md#41-syndrome-assignment)
shows the 74 age rows for the 40 active bacteria. The [source](../src/engine_v3/syndrome.rs)
also retains the two inactive entries for *H. pylori* and MDR-TB.
All 42 identifiers occur in [the population catalogue](../src/simulation/population.rs).
The *Enterobacter* spp. and *E. cloacae* entries share one set of weights.

## Reading the source

A row starts at the given age in days, inclusive. Each organism has a row at
birth and may have later rows at 1, 5, 18, 50 and 70 model years of 365 days.
Only group B streptococcus and *E. coli* use day 90 as an additional boundary.
The last applicable row at acquisition stays in effect for that episode.

Read each array in site order 1 through 10. Divide each integer by 1,000 to
get a percentage. Every row totals 100,000. Zero weights occupy no interval.
The uniform roll runs from 0 through 99,999. The first cumulative limit above
the roll determines the site. No named organism uses the equal-weight fallback.
Site 0 denotes the absence of an active syndrome.

## Catalogue labels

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

## Verification

Run `cargo test --lib engine_v3::syndrome::tests` to check the compiled weights,
both sides of the age transitions, the first and last draw for every non-empty
site interval, observed sampling frequencies, the all-age union used for
empirical surveillance, the four STI proxies and the prior bone and joint shares.
The compiled scientific identity covers the scale, age boundaries, row offsets
and cumulative weights.

To check a publication update, expand the age ranges in section 4.1 for each
active catalogue identifier. Read a dash as zero and multiply each percentage
by 1,000. Compare all ten entries against the corresponding source row,
including ages at the start and end of the range. The former V1 comparison
concerned whole percentages and a different allocation. It does not validate
the present assumptions.

Checks of the code and transcription establish which probabilities the model
uses. Clinical validity requires separate review of episode definitions,
age-specific incidence and subsequent outcomes.
