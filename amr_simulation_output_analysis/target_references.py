"""Sources for the AMR paper pages and section 12.1 of the manual.

Bibliographic metadata only. The numerical inputs and eligibility still come
from the run's verified reference set. No network access at report time.
"""
from html import escape
from pathlib import Path
import re


SOURCES = {
    "pathogens23": (
        "GBD 2023 · associated deaths, Figures 2 and 3",
        "https://doi.org/10.1016/S1473-3099(26)00583-9",
    ),
    "tbNotify": (
        "WHO · 2023 TB notifications",
        "https://www.who.int/teams/global-tuberculosis-programme/tb-reports/global-tuberculosis-report-2024/tb-diagnosis-and-treatment/2-1-case-notifications",
    ),
    "tbDuration": (
        "WHO · tuberculosis treatment and care",
        "https://iris.who.int/bitstream/handle/10665/380799/9789240107243-eng.pdf#page=18",
    ),
    "acCDC": (
        "CDC · carbapenem-resistant Acinetobacter, US hospitals",
        "https://arpsp.cdc.gov/artr/acinetobacter",
    ),
    "acIsrael": (
        "Israel · national A. baumannii bloodstream infection study",
        "https://pubmed.ncbi.nlm.nih.gov/37764022/",
    ),
    "ausBSI": (
        "Australian Enterococcal Sepsis Outcome Program · 2020, Table 2",
        "https://agargroup.org.au/wp-content/uploads/2022/09/AESOP-2020-Final-V1.0-for-web.pdf#page=12",
    ),
    "haiReview": (
        "Hospital-associated resistant infections · surveys in 99 countries",
        "https://doi.org/10.1371/journal.pmed.1004178",
    ),
    "globalInpatient": (
        "GBD · inpatient utilisation through 2016",
        "https://pmc.ncbi.nlm.nih.gov/articles/PMC6323358/",
    ),
    "admissions19": (
        "Global inpatient utilisation · 2019 estimates, conference abstract",
        "https://pmc.ncbi.nlm.nih.gov/articles/PMC10596635/",
    ),
    "stay": (
        "OECD Health at a Glance 2025 · acute hospital activity",
        "https://www.oecd.org/en/publications/health-at-a-glance-2025_8f9e3f98-en/full-report/hospital-activity_8d89d2a3.html",
    ),
    "maledAdmit": (
        "MAL-ED · severity scores, consultations and hospital admission",
        "https://pmc.ncbi.nlm.nih.gov/articles/PMC5084640/",
    ),
    "shigAdmit": (
        "USDA · US foodborne Shigella outcomes, Fig. 18",
        "https://ers.usda.gov/sites/default/files/_laserfiche/publications/43984/52807_eib140.pdf#page=41",
    ),
    "urinaryAdmit": (
        "Admission within 30 days after lower UTI in primary care",
        "https://pmc.ncbi.nlm.nih.gov/articles/PMC10394611/",
    ),
    "adultSepsis": (
        "Sepsis-3 · adult clinical definition",
        "https://pubmed.ncbi.nlm.nih.gov/26903338/",
    ),
    "childSepsis": (
        "Phoenix · paediatric clinical definition",
        "https://pubmed.ncbi.nlm.nih.gov/38245889/",
    ),
    "aware25": (
        "WHO AWaRe classification (2025)",
        "https://www.who.int/publications/i/item/B09489",
    ),
    "awareList": (
        "WHO Antibiotics Portal · group by formulation",
        "https://aware.essentialmeds.org/list",
    ),
    "glassFig9": (
        "WHO GLASS 2022 · Figure 9, subgroup shares across 60 reporting areas",
        "https://iris.who.int/bitstream/handle/10665/381094/9789240108127-eng.pdf#page=23",
    ),
    "overlap": (
        "Outpatient prescription, DDD and therapy-day measures (2019)",
        "https://academic.oup.com/ofid/article/6/Supplement_2/S62/5604687",
    ),
    "ecdcPPS": (
        "ECDC · acute hospital point prevalence survey 2022–2023",
        "https://www.ecdc.europa.eu/sites/default/files/documents/healthcare-associated-point-prevalence-survey-acute-care-hospitals-2022-2023.pdf#page=70",
    ),
    "globalPPS": (
        "Versporten et al. · Global PPS in 53 countries",
        "https://pubmed.ncbi.nlm.nih.gov/29681513/",
    ),
    "gbd19": (
        "Ikuta et al. · GBD 2019, 33 bacterial pathogens",
        "https://pubmed.ncbi.nlm.nih.gov/36423648/",
    ),
    "gbd23": (
        "GBD 2023 · 101 pathogens, 1990–2023",
        "https://pubmed.ncbi.nlm.nih.gov/43216595/",
    ),
    "klein": (
        "Klein et al. · consumption in 2016–2023",
        "https://pmc.ncbi.nlm.nih.gov/articles/PMC11626136/",
    ),
    "ddd": (
        "WHO · definition and limitations of the DDD",
        "https://www.who.int/tools/atc-ddd-toolkit/about-ddd",
    ),
    "glass": (
        "WHO · GLASS antibiotic consumption measure",
        "https://www.who.int/data/gho/indicator-metadata-registry/imr-details/5766",
    ),
    "who26": (
        "WHO · GLASS update, 30 November 2026",
        "https://www.who.int/news/item/30-11-2026-who-updates-the-global-dashboard-on-antimicrobial-resistance-and-use",
    ),
    "ferg": (
        "WHO diarrhoeal burden analysis · Table 3, global column",
        "https://journals.plos.org/plosmedicine/article?id=10.1371/journal.pmed.1005307#pmed.1005307.t003",
    ),
    "ferg2": (
        "Majowicz et al. · all routes and foodborne estimates",
        "https://pubmed.ncbi.nlm.nih.gov/42296981/",
    ),
    "uti": (
        "GBD 2021 · urinary tract infections",
        "https://www.healthdata.org/sites/default/files/disease_and_injury/gbd_2021/topic_pdf/cause/595.pdf#page=1",
    ),
    "ints": (
        "WHO · iNTS estimates for 2019",
        "https://www.who.int/teams/immunization-vaccines-and-biologicals/diseases/nontyphoidal-salmonella-disease",
    ),
    "sepsis": (
        "GBD 2021 Global Sepsis Collaborators · 1990–2021",
        "https://pubmed.ncbi.nlm.nih.gov/41135560/",
    ),
    "sepsis2": (
        "Lancet Global Health · 2019 and 2021 estimates",
        "https://www.sciencedirect.com/science/article/pii/S2214109X25003560",
    ),
    "gbdints": (
        "GBD 2023 · enteric disease mortality",
        "https://www.sciencedirect.com/science/article/pii/S1473309926001945",
    ),
    "world": (
        "World Bank population via FRED · annual series",
        "https://fred.stlouisfed.org/data/SPPOPTOTLWLD",
    ),
    "utip": (
        "UTI aetiology review · community and complicated disease",
        "https://www.nature.com/articles/s41579-024-01092-4",
    ),
    "bsi": (
        "High-income E. coli bacteraemia review",
        "https://pubmed.ncbi.nlm.nih.gov/32406495/",
    ),
    "invasive": (
        "GBD 2021 · invasive Salmonella analysis",
        "https://journals.plos.org/plosntds/article?id=10.1371/journal.pntd.0012960",
    ),
    "typhoid": (
        "GBD 2021 · typhoid",
        "https://www.healthdata.org/sites/default/files/disease_and_injury/gbd_2021/topic_pdf/cause/319.pdf#page=1",
    ),
    "para": (
        "UNDRR · paratyphoid fever, 2021 GBD estimate",
        "https://www.undrr.org/understanding-disaster-risk/terminology/hips/bi0225",
    ),
    "gas": (
        "Global Strep A sore throat review",
        "https://pmc.ncbi.nlm.nih.gov/articles/PMC9124702/",
    ),
    "gaswho": (
        "WHO guideline · Strep A pharyngitis",
        "https://www.ncbi.nlm.nih.gov/books/NBK609686/",
    ),
    "lri": (
        "GBD 2021 · lower respiratory infections",
        "https://pmc.ncbi.nlm.nih.gov/articles/PMC11339187/",
    ),
    "whosti": (
        "WHO · STI estimates, ages 15–49",
        "https://iris.who.int/bitstream/handle/10665/342813/9789240030992-eng.pdf#page=20",
    ),
    "syph": (
        "WHO · syphilis",
        "https://www.who.int/news-room/fact-sheets/detail/syphilis",
    ),
    "syph2": (
        "WHO · STI strategic information",
        "https://www.who.int/teams/global-hiv-hepatitis-and-stis-programmes/stis/strategic-information",
    ),
    "chol": (
        "WHO · cholera",
        "https://www.who.int/news-room/fact-sheets/detail/cholera",
    ),
    "pert": (
        "GBD 2023 · pertussis",
        "https://www.nature.com/articles/s41591-026-04660-8",
    ),
    "lister": (
        "Global listeriosis review · 2010",
        "https://pubmed.ncbi.nlm.nih.gov/25241232/",
    ),
    "cdi": (
        "CDC · US EIP reporting sites, 2023",
        "https://www.cdc.gov/healthcare-associated-infections/media/pdfs/2023-CDI-Report-508.pdf#page=1",
    ),
    "iid": (
        "UK IID2 · corrected consultation and illness rates",
        "https://pmc.ncbi.nlm.nih.gov/articles/PMC3230829/",
    ),
    "uk": (
        "UK evidence review · Campylobacter hospitalisations",
        "https://pmc.ncbi.nlm.nih.gov/articles/PMC9198779/",
    ),
    "us": (
        "US CDC · foodborne illnesses, circa 2019",
        "https://www.cdc.gov/food-safety/php/data-research/foodborne-illness-burden/",
    ),
    "au": (
        "Glass et al. · Australia, circa 2019",
        "https://journals.sagepub.com/doi/10.1089/fpd.2023.0015",
    ),
    "maled": (
        "MAL-ED · clinical definitions and severity",
        "https://pmc.ncbi.nlm.nih.gov/articles/PMC6227251/",
    ),
    "malab": (
        "MAL-ED · antibiotic use under age two",
        "https://bmjopen.bmj.com/content/12/4/e058740",
    ),
    "mgEvidence": (
        "WHO · limitations of population evidence on M. genitalium",
        "https://iris.who.int/bitstream/handle/10665/371498/9789240077126-eng.pdf#page=9",
    ),
    "mgIncidence": (
        "M. genitalium incidence and persistence · systematic review",
        "https://pubmed.ncbi.nlm.nih.gov/31055469/",
    ),
    "utitrial": (
        "Gágyor et al. · randomised trial in uncomplicated UTI",
        "https://www.bmj.com/content/351/bmj.h6544",
    ),
    "gram": (
        "GRAM · bacterial AMR in 2019, Murray et al. (2022)",
        "https://doi.org/10.1016/S0140-6736(21)02724-0",
    ),
    "klein18": (
        "Klein et al. (2018) · global use in 2000–2015",
        "https://doi.org/10.1073/pnas.1717295115",
    ),
    "browne": (
        "Browne et al. (2021) · global use in 2000–2018",
        "https://doi.org/10.1016/S2542-5196(21)00280-1",
    ),
    "vb": (
        "Van Boeckel et al. (2014) · pharmaceutical sales",
        "https://doi.org/10.1016/S1473-3099(14)70780-7",
    ),
    "esac": (
        "ECDC ESAC-Net · consumption, 2023",
        "https://www.ecdc.europa.eu/en/publications-data/antimicrobial-consumption-eueea-esac-net-annual-epidemiological-report-2023",
    ),
    "ears": (
        "ECDC EARS-Net · resistance, 2023",
        "https://www.ecdc.europa.eu/en/publications-data/antimicrobial-resistance-eueea-ears-net-annual-epidemiological-report-2023",
    ),
    "aware": (
        "WHO · AWaRe classification",
        "https://www.who.int/publications/i/item/WHO-MHP-HPS-EML-2023.04",
    ),
    "dddCC": (
        "WHO Collaborating Centre · DDD methodology",
        "https://atcddd.fhi.no/ddd/definition_and_general_considera/",
    ),
    "glassuse": (
        "WHO GLASS · antibiotic use, 2022",
        "https://www.who.int/publications/i/item/9789240108127",
    ),
    "eucastCategories": (
        "EUCAST · clinical susceptibility categories",
        "https://www.eucast.org/bacteria/clinical-breakpoints-and-interpretation/definition-of-s-i-and-r/",
    ),
    "glassAMR": (
        "WHO GLASS · surveillance report 2025, chapter 3",
        "https://www.who.int/publications/i/item/9789240116337/",
    ),
    "glasscore": (
        "WHO · GLASS surveillance",
        "https://www.who.int/initiatives/glass",
    ),
    "ecgut": ("E. coli carriage in the human gut", "https://pmc.ncbi.nlm.nih.gov/articles/PMC9075585/"),
    "kpgut": ("Tromsø population study of Klebsiella carriage", "https://pubmed.ncbi.nlm.nih.gov/34182896/"),
    "entgut": ("Enterococci in healthy Portuguese adults", "https://pmc.ncbi.nlm.nih.gov/articles/PMC11784074/"),
    "bfgut": ("B. fragilis species and group in healthy adults", "https://pubmed.ncbi.nlm.nih.gov/6102157/"),
    "spchild": ("Pneumococcal carriage in children", "https://journals.plos.org/plosone/article?id=10.1371/journal.pone.0103293"),
    "spadult": ("Pneumococcal carriage in adults", "https://pubmed.ncbi.nlm.nih.gov/38514352/"),
    "gasc": ("Group A streptococcal carriage", "https://journals.plos.org/plosntds/article?id=10.1371/journal.pntd.0006335"),
    "gbsc": ("Group B streptococci in non-pregnant populations", "https://pubmed.ncbi.nlm.nih.gov/33813109/"),
    "hic": ("H. influenzae carriage in China", "https://pubmed.ncbi.nlm.nih.gov/31226950/"),
    "morc": ("M. catarrhalis carriage by age", "https://pubmed.ncbi.nlm.nih.gov/2126266/"),
    "ausresp": ("Australian respiratory carriage survey", "https://pmc.ncbi.nlm.nih.gov/articles/PMC2974682/"),
    "menc": ("Meningococcal carriage by age", "https://pubmed.ncbi.nlm.nih.gov/21075057/"),
    "cdcar": ("Asymptomatic toxigenic C. difficile carriage", "https://doi.org/10.1186/s13099-024-00674-0"),
    "cdkid": ("C. difficile detection in children", "https://pubmed.ncbi.nlm.nih.gov/34338715/"),
    "staphc": ("S. aureus and methicillin resistance in community studies", "https://pubmed.ncbi.nlm.nih.gov/40054669/"),
    "mrsac": ("MRSA carriage in children", "https://pubmed.ncbi.nlm.nih.gov/38296611/"),
    "mrsat": ("MRSA carriage in healthy populations", "https://doi.org/10.3390/pathogens10081000"),
    "vrec": ("VRE carriage in the general public", "https://academic.oup.com/jac/article/80/4/908/7978105"),
    "ESBL": (
        "Community ESBL-producing E. coli carriage · meta-analysis (2025)",
        "https://pubmed.ncbi.nlm.nih.gov/39866328/",
    ),
    "hmp": (
        "Human Microbiome Project (2012)",
        "https://doi.org/10.1038/nature11234",
    ),
    "wert": (
        "Wertheim et al. (2005) · S. aureus nasal carriage",
        "https://doi.org/10.1016/S1473-3099(05)70295-4",
    ),
    "bogaert": (
        "Bogaert et al. (2004) · pneumococcal carriage",
        "https://doi.org/10.1016/S1473-3099(04)00938-7",
    ),
    "gorrie": (
        "Gorrie et al. (2017) · Klebsiella carriage in intensive care",
        "https://doi.org/10.1093/cid/cix270",
    ),
    "verani": (
        "Verani et al. (2010) · group B streptococci",
        "https://www.cdc.gov/mmwr/preview/mmwrhtml/rr5910a1.htm",
    ),
    "forslund": (
        "Forslund et al. (2013) · gut resistome",
        "https://doi.org/10.1101/gr.155465.113",
    ),
    "troeger": (
        "Troeger et al. (2018) · diarrhoeal disease",
        "https://doi.org/10.1016/S1473-3099(18)30362-1",
    ),
    "guh": (
        "Guh et al. (2020) · C. difficile",
        "https://doi.org/10.1056/NEJMoa1910215",
    ),
    "tbhist": (
        "WHO · global tuberculosis reports",
        "https://www.who.int/teams/global-programme-on-tuberculosis-and-lung-health/tb-reports",
    ),
    "hp": (
        "Plummer et al. (2015) · H. pylori and gastric cancer",
        "https://doi.org/10.1002/ijc.28999",
    ),
    "rowley": (
        "Rowley et al. (2019) · STI estimates",
        "https://doi.org/10.2471/BLT.18.228486",
    ),
    "havelaar": (
        "Havelaar et al. (2015) · foodborne burden",
        "https://doi.org/10.1371/journal.pmed.1001923",
    ),
    "pertold": (
        "WHO · pertussis surveillance standards",
        "https://www.who.int/publications/m/item/vaccine-preventable-diseases-surveillance-standards-pertussis",
    ),
    "stiold": (
        "WHO · STI fact sheet",
        "https://www.who.int/news-room/fact-sheets/detail/sexually-transmitted-infections-%28stis%29",
    ),
    "bppl": (
        "WHO Bacterial Priority Pathogens List, 2024, Annex 2, Table A2.1",
        "https://iris.who.int/bitstream/handle/10665/376776/9789240093461-eng.pdf#page=43",
    ),
    "jgar": (
        "E. faecium reference review",
        "https://doi.org/10.1016/j.jgar.2025.12.018",
    ),
    "ct": (
        "C. trachomatis reference review",
        "https://doi.org/10.3947/ic.2025.0081",
    ),
    "tp1": (
        "T. pallidum reference review (I)",
        "https://doi.org/10.1177/09564624251352053",
    ),
    "tp2": (
        "T. pallidum reference review (II)",
        "https://doi.org/10.3201/eid3202.251060",
    ),
    "pps": (
        "Global-PPS · adult inpatient prescribing (2015)",
        "https://pubmed.ncbi.nlm.nih.gov/29681513/",
    ),
    "dx_uti": (
        "English general practice · suspected lower UTI, 2015–2022",
        "https://bmjopen.bmj.com/content/14/8/e084485",
    ),
    "dx_gi": (
        "US FoodNet · acute diarrhoea, 2018–2019",
        "https://pubmed.ncbi.nlm.nih.gov/39509171/",
    ),
    "dx_time": (
        "Tabak et al. · time to blood culture results in 13 US hospitals",
        "https://pubmed.ncbi.nlm.nih.gov/30135230/",
    ),
    "dx_sepsis": (
        "Rhee et al. · empirical therapy in culture-positive sepsis",
        "https://pubmed.ncbi.nlm.nih.gov/32297949/",
    ),
    "dx_rapid": (
        "Rapid diagnostics and stewardship · network meta-analysis",
        "https://pubmed.ncbi.nlm.nih.gov/38676943/",
    ),
    "cdi24": (
        "CDC · US EIP reporting sites, 2024",
        "https://www.cdc.gov/healthcare-associated-infections/media/pdfs/2024-CDI-Report-508.pdf",
    ),
    "cdi_trial": (
        "Louie et al. · recurrence within four weeks of completing therapy",
        "https://pubmed.ncbi.nlm.nih.gov/21288078/",
    ),
    "discord": (
        "Kadri et al. · empirical concordance in bloodstream infections",
        "https://pubmed.ncbi.nlm.nih.gov/32916100/",
    ),
    "recurrence": (
        "CDC · recurrence after C. difficile",
        "https://www.cdc.gov/c-diff/after/",
    ),
    "UKbsi": (
        "UKHSA · bloodstream and CDI surveillance 2024–25",
        "https://www.gov.uk/government/statistics/mrsa-mssa-and-e-coli-bacteraemia-and-c-difficile-infection-annual-epidemiological-commentary/annual-epidemiological-commentary-gram-negative-mrsa-mssa-bacteraemia-and-c-difficile-infections-up-to-and-including-financial-year-2024-to-2025",
    ),
    "vidac": (
        "VIDA · childhood diarrhoea prescribing in three countries",
        "https://pubmed.ncbi.nlm.nih.gov/37074427/",
    ),
    "ukrx": (
        "Pouwels et al. · English primary care durations",
        "https://www.bmj.com/content/364/bmj.l440",
    ),
    "usrx": (
        "US outpatient treatment durations (2017)",
        "https://pubmed.ncbi.nlm.nih.gov/32936884/",
    ),
    "reg": (
        "Resistance source register (frozen reference)",
        "https://github.com/UCL/amr/blob/ecc9894a4a7a0ef35521da4e4d0c6ec68df5b2c8/data/v3/resistance_target_sources_v2.csv",
    ),
    "ranges": (
        "Reference ranges and source classifications",
        "https://github.com/UCL/amr/blob/ecc9894a4a7a0ef35521da4e4d0c6ec68df5b2c8/data/v3/calibration_target_ranges_v1.csv",
    ),
    "feder": (
        "IQVIA · MIDAS sales data",
        "https://www.iqvia.com/solutions/commercialization/data-and-information-management/midas",
    ),
    "agar": (
        "Coombs et al. · Australian enterococcal surveillance",
        "https://pubmed.ncbi.nlm.nih.gov/41248469/",
    ),
    "altun": (
        "Altun et al. · enterococcal surveillance",
        "https://doi.org/10.36519/kd.2025.5110",
    ),
    "atc": (
        "WHO ATC group J01",
        "https://atcddd.fhi.no/atc_ddd_index/?code=J01",
    ),
    "surv": (
        "WHO · report and supporting material",
        "https://www.who.int/publications/i/item/9789240093461",
    ),
    "gbd19full": (
        "GBD 2019 · all-age mortality rate",
        "https://pmc.ncbi.nlm.nih.gov/articles/PMC9763654/",
    ),
}

# A study cited for a possible future comparison must never be presented
# as the origin of a plotted value. T2 is Supplementary Table S2.
_REVISED_ESTIMATES = (
    (
        "1 16", "Clinical review thresholds",
        "The review thresholds are screening judgements. The studies differ in age, setting, infection "
        "definition and timing. No threshold on its own proves clinical impossibility. Hospital admission "
        "during an infection may have another cause. Review suspected discrepancies before selection.",
        "adultSepsis childSepsis maledAdmit urinaryAdmit gas uti",
    ),
    (
        "1", "Incidence scale",
        "The all-organism range draws on the same evidence as Figure 13. Count it once when judging fit.",
        "ferg gas uti",
    ),
    (
        "3", "Rifamycin share",
        "About 8.2 million TB notifications in 2023 and approximately six months of exposure suggest four million users per day. "
        "The illustrative share allows for incomplete treatment, different regimens, other uses and uncertain total drug-days.",
        "tbNotify tbDuration klein",
    ),
    (
        "4", "Updated mortality comparisons",
        "GBD 2023 estimates associated deaths across pathogens. The separate enteric analysis estimates deaths due to infection. "
        "It gives 76,700 for invasive non-typhoidal Salmonella and 82,800 for both enteric fevers together. "
        "Broader ranges allow for differences in attribution. Pertussis estimates also differ by definition.",
        "pathogens23 gbdints pert",
    ),
    (
        "13", "All-site infection estimates",
        "The estimates include episodes without ordinary symptoms. Several uncommon organisms have only an indirect "
        "estimate based on mortality and assumed case fatality. Do not count such comparisons twice.",
        "pathogens23 lister ausBSI guh cdi24",
    ),
    (
        "16", "Where infection began",
        "Reference ranges are judgements for all acquisitions. The US reported 37% hospital onset among hospitalised "
        "carbapenem-resistant Acinetobacter cases. Around two thirds of Israeli A. baumannii bloodstream infections "
        "started in hospital. Species, selection, specimens, onset rules and exposure after discharge differ.",
        "acCDC acIsrael UKbsi ausBSI haiReview cdi24",
    ),
    (
        "16", "Other sites and settings",
        "Illness and transmission settings inform the ordering of the assumptions. These sources do not estimate the global percentage acquired in hospital.",
        "ferg whosti mgEvidence lri ints uti utip gbdints gas lister chol pert",
    ),
)

GROUPS = _REVISED_ESTIMATES + (
    (
        "1", "Headline mortality",
        "The historical count measures deaths associated with 33 bacteria. The model assigns a cause to each death.",
        "gbd19 gbd19full",
    ),
    (
        "1", "Users and drug volume",
        "Consumption informed the historical daily-user proxy. A defined daily dose is an adult dose unit.",
        "klein18 browne esac glassuse dddCC",
    ),
    (
        "1", "Incidence and sepsis",
        "Overall incidence and bacterial sepsis are judgements. The sepsis study covers all causes.",
        "ferg2 sepsis ranges",
    ),
    (
        "1", "Review evidence",
        "The new study includes chronic sequelae. The headline retains the earlier bacterial comparison.",
        "gbd23 klein ddd glass who26",
    ),
    (
        "1", "Review evidence",
        "The sensitivity exercise compares all-cause sepsis years and separates enteric illness from urinary disease.",
        "sepsis2 ferg uti world",
    ),
    (
        "2i 2ii 2iii 2A 2B T2", "Resistance comparisons",
        "The source register distinguishes published evidence, modelling assumptions and withdrawn values. The legacy files do not identify a primary study for every cell.",
        "reg gram glasscore ears",
    ),
    (
        "2i 2ii 2iii 2A 2B T2", "Review of resistant pairs",
        "These studies informed earlier exclusions or priors for enterococci and sexually transmitted infections. They do not supply a reference estimate for every drug in a class.",
        "jgar agar altun ct tp1 tp2",
    ),
    (
        "2i 2ii 2iii", "Interpretation of the review-informed estimates",
        "WHO GLASS describes resistance in tested specimens. GRAM combines multiple sources and EARS-Net focuses on invasive isolates. These sources give clinical context. The grey ranges for all active infection-days reflect modelling judgement.",
        "glassAMR eucastCategories",
    ),
    (
        "2A 2B 7 T2", "Review evidence",
        "The proposed bloodstream indicators concern tested isolates. They are distinct from resistance in all infections or person-days.",
        "glassAMR",
    ),
    (
        "3", "Class shares",
        "The review-informed class estimates combine consumption data with prescribing judgements. Classification manuals define categories.",
        "vb klein18 browne esac glassuse aware atc feder",
    ),
    (
        "1 3 9", "Antibiotic exposure",
        "Sales volume, days of therapy and treated people have different units. The 100–170 million user and 12–21 drug-day ranges are illustrative model assumptions.",
        "klein ddd glass overlap",
    ),
    (
        "3", "Drug class comparisons",
        "Country medians and interquartile ranges are shares of DDDs. The Access comparison uses reported consumption. Model shares count current drug-days.",
        "glassFig9 aware25 awareList who26",
    ),
    (
        "1 3 9 16", "Inpatient antimicrobial use",
        "The surveys cover different ages, hospitals and antimicrobial products. They motivate broad checks for inpatient antibiotic use only.",
        "ecdcPPS globalPPS",
    ),
    (
        "1 16", "Hospital utilisation",
        "The estimates draw on studies of admissions, discharges and acute stays. Occupancy and scaled totals are derived checks.",
        "globalInpatient admissions19 stay",
    ),
    (
        "1 16", "Clinical definitions",
        "Clinical definitions rely on organ dysfunction. The model has an underlying sepsis state and counts onsets even without ordinary symptoms.",
        "adultSepsis childSepsis sepsis",
    ),
    (
        "16", "Severity and admission",
        "These studies inform the gastrointestinal and urinary ranges. For MAL-ED, 143 hospitalisations represent 1.4% of 10,159 episodes and 4.0% of the 3,578 episodes for which care was sought.",
        "maled maledAdmit us uk au shigAdmit urinaryAdmit",
    ),
    (
        "4", "Organism mortality",
        "These are source families for the historical estimates. Some organism rows use allocations or assumptions.",
        "gbd19 gram troeger guh ranges",
    ),
    (
        "4", "Excluded historical references",
        "TB and H. pylori are excluded from the infection mortality comparison.",
        "tbhist hp",
    ),
    (
        "4 8 14", "Review evidence",
        "Age, region, cause and organism scope require alignment before a new comparison.",
        "gbd19 gbd23",
    ),
    (
        "4 13", "Review evidence",
        "Invasive non-typhoidal Salmonella requires separate incidence and mortality definitions.",
        "ints invasive gbdints",
    ),
    (
        "5", "Carriage",
        "Sites, ages and study populations differ. The file also contains assumptions and design constraints.",
        "hmp wert bogaert gorrie verani forslund ranges",
    ),
    (
        "5", "Intestinal carriage",
        "Studies of individual populations and species inform the working all-age estimates. Detection methods and taxonomy vary.",
        "ecgut kpgut entgut bfgut",
    ),
    (
        "5", "Respiratory and genitourinary carriage",
        "Age, specimen site, region and vaccination affect estimates. Pregnancy and childhood studies alone cannot represent the whole population.",
        "spchild spadult gasc gbsc hic morc ausresp menc",
    ),
    (
        "5", "C. difficile",
        "The model includes carriage irrespective of toxin status. Detection rates differ by age and clinical population.",
        "cdcar cdkid",
    ),
    (
        "5 S2", "Staphylococcal carriage",
        "Carriage of S. aureus, the proportion of isolates resistant and population MRSA carriage have different denominators.",
        "staphc mrsac mrsat",
    ),
    (
        "S2", "Resistant intestinal carriage",
        "ESBL-producing E. coli and VRE studies inform broad population checks. A drug-specific model effect is an imperfect proxy.",
        "ESBL vrec",
    ),
    (
        "6", "Review evidence",
        "Historical comparisons require compatible tested populations and sampling years.",
        "glassAMR ears",
    ),
    (
        "9", "Review evidence",
        "Inpatient exposure, outpatient duration and prescribing in childhood diarrhoea use different populations.",
        "pps ukrx usrx malab vidac",
    ),
    (
        "S5", "Community testing",
        "Among suspected lower urinary tract infections in English general practice, 42.2% had a urine culture and 8.5% had a recorded positive culture. In the US FoodNet survey, 22.0% of people with acute diarrhoea sought care and 4.7% submitted a stool sample. The survey includes those who never sought care. Both studies include illness without confirmed bacterial infection. Sampling, positive cultures and model identification have different denominators.",
        "dx_uti dx_gi",
    ),
    (
        "S5", "Timing",
        "In 13 US hospitals, median times from blood collection were 1.81 days to identification and 2.71 days to AST. The model starts its clocks at acquisition and AST ordering respectively. Specimen collection is unobserved. Rapid diagnostics with stewardship shortened time to optimal treatment by an estimated 18 hours compared with conventional testing with stewardship. Use that comparison in a later policy check with daily timing.",
        "dx_time dx_rapid",
    ),
    (
        "9 S5", "Targeted treatment",
        "In the 2015 Global PPS, 20.9% of adult inpatient antibiotic prescriptions for community-acquired infections and 36.9% for healthcare-associated infections were targeted. Figure 9 counts people across settings. S5 counts episodes and classifies care setting at entry. Neither percentage is a direct target.",
        "pps",
    ),
    (
        "10 S5", "Empirical treatment",
        "In US patients with culture-positive community-onset sepsis, 81.6% of assessable cases received adequate empirical antibiotics. This selected population and laboratory definition differ from model activity at underlying sepsis onset and from targeted treatment in S5.",
        "dx_sepsis",
    ),
    (
        "13 16", "Review evidence",
        "US EIP sites reported 124.4 incident C. difficile cases per 100,000 in 2024, including 67.4 community-associated and 57.0 healthcare-associated. Cases required age at least one year and a positive test after eight weeks without a positive. Prior antibiotic exposure over 12 weeks was reported for 70% of reviewed cases. The trial reported four-week recurrence of 15.4% with fidaxomicin and 25.3% with vancomycin among initial responders. Keep surveillance and trial outcomes separate from acquisition and symptom return.",
        "cdi24 cdi_trial",
    ),
    (
        "10 S5", "Review evidence",
        "Laboratory discordance in bloodstream infections and the model’s activity threshold measure different quantities.",
        "discord sepsis",
    ),
    (
        "13", "Incidence estimates and plausible ranges",
        "The plot combines the historical incidence register with the Stage 5B revisions. The clinical comparisons in the footnotes use the source-year population. They share evidence with the plot.",
        "ranges ferg2 gram gbd19 havelaar rowley stiold chol pertold",
    ),
    (
        "13", "M. genitalium incidence",
        "The evidence concerns selected populations. The all-age point and tenfold bounds in Figure 13 are provisional modelling assumptions.",
        "mgEvidence mgIncidence",
    ),
    (
        "13", "Review evidence",
        "New gastrointestinal and urinary comparisons use clinical episodes and source-year denominators. The four diarrhoeal E. coli estimates are considered together.",
        "ferg world uti utip",
    ),
    (
        "13", "Review evidence",
        "Check site and age restrictions for respiratory illness and enteric fever.",
        "gas gaswho lri pert typhoid para",
    ),
    (
        "13", "Review evidence",
        "Use ages 15–49 for the STI references. The listeriosis and CDI estimates differ in place and time.",
        "whosti syph syph2 lister cdi",
    ),
    (
        "13 S8 16", "Review evidence",
        "Community illness, consultation, antibiotic receipt and hospitalisation have separate denominators. Comparisons are specific to the study populations.",
        "iid uk us au maled malab vidac",
    ),
    (
        "13 S8 16", "Review evidence",
        "Urinary origin among bloodstream cases, deferred treatment of selected UTIs and CDI recurrence are separate clinical checks.",
        "bsi UKbsi utitrial recurrence",
    ),
    (
        "15", "Reference bands",
        "The WHO mortality categories summarise selected patient cohorts with differing follow-up. They provide clinical context and carry no statistical coverage probability.",
        "bppl surv",
    ),
)


def _page(stem: str) -> str:
    match = re.fullmatch(r"(?:Supplementary_)?Figure_([A-Za-z0-9]+)__.+", Path(stem).name)
    return match.group(1) if match else ""


def source_links(keys: str) -> str:
    links = []
    for key in keys.split():
        name, url = SOURCES[key]
        links.append(f'<a href="{escape(url, quote=True)}">{escape(name)}</a>')
    return " · ".join(links)


def source_notes(stem: str, *, table: bool = False, revised: bool = True,
                 headline_topics: set[str] | None = None) -> list[str]:
    """Group direct references and prospective evidence separately."""
    page = "T2" if table else _page(stem)
    notes = []
    review = []
    for group in GROUPS:
        pages, topic, description, keys = group
        if page not in pages.split():
            continue
        # Clinical context still applies when the plotted estimates come
        # from a supplied file or the figure has no matched comparison.
        if page == "1" and headline_topics is not None:
            if topic not in headline_topics:
                continue
        elif not revised and (group in _REVISED_ESTIMATES or (page in {"4", "13"} and topic != "Review evidence")):
            continue
        text = escape(description) + " " + source_links(keys)
        if topic == "Review evidence":
            review.append(f"<p>{text}</p>")
        else:
            notes.append(f"<strong>{escape(topic)}.</strong> {text}")
    if review:
        label = ("Clinical evidence and context (study-specific subsets are not scoring inputs)"
                 if page == "13" else "Related evidence for interpretation and future comparisons")
        notes.append("<details><summary>" + label + "</summary>" + "".join(review) + "</details>")
    return notes


def manual_section() -> str:
    """The exact reference block tested against the committed manual."""
    lines = [
        "#### Sources by paper figure",
        "",
        "This list accompanies the HTML figure footnotes. The studies listed as review "
        "evidence inform proposed comparisons only. They do not change the published "
        "values in the frozen V3 input files. The register identifies judgement-based "
        "entries and gaps in the older evidence. T2 denotes Supplementary Table S2.",
        "",
    ]
    for pages, topic, description, keys in GROUPS:
        refs = []
        for key in keys.split():
            title, url = SOURCES[key]
            refs.append(f"[{title}]({url})")
        labels = ", ".join(pages.split())
        lines.append(f"- **{labels} · {topic}.** {description} " + " · ".join(refs))
    return "\n".join(lines)
