"""Clinical CDI surveillance and drug exposure in the standard V3 snapshot."""
from typing import TextIO

import pandas as pd

from .sti_treatment import DRUGS, LAST_DAY

COLUMN = 'cdi_window'
CLASSES = ('pen', 'bli', 'bli_anti_pseudomonal', 'bli_sulbactam', 'c1_2g', 'c3g', 'c3g_bli', 'c4g', 'anti_mrsa_ceph', 'siderophore_ceph', 'cft_avi', 'mer_vab', 'azt_avi', 'carb_group1', 'carb_group2', 'mono', 'fq', 'ag_group1', 'ag_group2', 'mls', 'lincosamides', 'glyc', 'lipoglycopeptides', 'tet', 'glycylcyclines', 'poly', 'oxa', 'chl', 'sulf', 'lipopeptides', 'streptogramins', 'nitrofurans', 'phosphonic_acids', 'nitroimidazoles', 'rifamycins', 'macrocycles', 'steroid_antibacterials', 'pleuromutilins', 'other')
AGE = ('0_5', '6_14', '15_49', '50_79', '80plus')
GROUPS = ('Any antibiotic', *DRUGS, *CLASSES)
N = len(GROUPS)
LINKED = 96 + 4 * N
WIDTH = LINKED + 2 * len(DRUGS)
ARMS = ('Oral vancomycin', 'Fidaxomicin', 'Metronidazole')
BANDS = ('<8', '8-10', '11-14', '15-28', '29+')


def counts(raw):
    cells = str(raw).split(';')
    if len(cells) != WIDTH or not all(x.isascii() and x.isdecimal() for x in cells):
        raise ValueError("Invalid CDI observation vector for 2022-25")
    v = list(map(int, cells))
    if (sum(v[1:3]) != v[0] or sum(v[4:7]) != v[0] or v[3] > v[1]
            or sum(v[77:82]) != v[0] or sum(v[20:22]) != v[16]
            or any(v[j+1] > v[j] or v[j] > sum(v[i:i+4]) or v[j+1] > v[i]
                   for i, j in ((8,90), (12,92), (16,94)))
            or sum(v[82:84]) != v[16] or sum(v[64:68]) != v[26]
            or sum(v[48:56:2]) != sum(v[16:20])
            or sum(v[49:56:2]) != v[16] or sum(v[56:62:2]) != sum(v[12:16])
            or sum(v[57:62:2]) != v[12] or v[22] > v[16] or v[28] > v[27]
            or any(v[i+1] > v[i] for i in (*range(32,46,2), *range(48,62,2)))
            or any(v[i+len(DRUGS)] > v[i] for i in range(LINKED, LINKED+len(DRUGS)))):
        raise ValueError("Inconsistent CDI observation counts")
    return v


def _rate(x, days):
    return f"{x * 36_500_000 / days:,.2f}" if days else "n/a"


def _fraction(x, total):
    return f"{x:,}/{total:,} ({100*x/total:.2f}%)" if total else "0/0 (n/a)"


def write_summary(handle: TextIO, frame: pd.DataFrame):
    if COLUMN not in frame:
        return
    fields = ['time_step', 'total_population', 'number_in_hospital', COLUMN,
              *(f'num_age_{a}' for a in AGE)]
    window = frame.loc[frame.time_step.between(LAST_DAY - 1459, LAST_DAY), fields]
    if window.time_step.tolist() != list(range(LAST_DAY-1459, LAST_DAY+1)):
        handle.write("\nCDI observations require a complete 2022-25 window.\n")
        return
    v = counts(window[COLUMN].iloc[-1])
    days = int(window.total_population.sum())
    hospital = int(window.number_in_hospital.sum())
    def line(s):
        handle.write(s + '\n')
    line("\nSymptomatic C. difficile infection (CDI), 2022-2025")
    line("New symptom episodes include returns after recovery. Incidence is per 100,000 person-years.")
    line(f"  Symptomatic episodes {v[0]:,}   Incidence {_rate(v[0], days)}   Identified {v[7]:,}")
    line(f"  Onset in hospital {v[2]:,} ({_rate(v[2], hospital)})   Community {v[1]:,} "
         f"({_rate(v[1], days-hospital)})   Community within 84 days of discharge {v[3]:,}")
    for j, a in enumerate(AGE):
        line(f"  Age {a.replace('_', '-').replace('plus','+')}   {v[77+j]:,} episodes   "
             f"{_rate(v[77+j], int(window['num_age_'+a].sum()))}")
    line("  Onset uses the symptomatic day. The 84-day post-discharge flag approximates recent healthcare exposure.")
    if frame.time_step.min() > LAST_DAY - 1459 - 90:
        line("  Caution: the simulation lacks a full 90-day lead-in. Early histories may be incomplete.")
    line("Recurrence percentages use starts with the whole follow-up period available on the calendar.")
    line("Death competes with recurrence. Outcome counts after each percentage include all starts.")
    for i, label in [(8, 'Surveillance proxy, 14-56 days from identification'),
                     (12, 'Clinical recurrence within 28 days of completing directed treatment'),
                     (16, 'Symptom return within 56 days of clinical recovery')]:
        n, died, event_free, censored = v[i:i+4]
        j = {8:90, 12:92, 16:94}[i]
        line(f"  {label}   {_fraction(v[j+1], v[j])}   All returns {n:,}   Died first {died:,}   "
             f"Event-free {event_free:,}   Censored {censored:,}")
    line("  Identification approximates a positive specimen. The clinical cohort requires recovery by the first drug-free day.")
    line(f"  Same episode {v[20]:,}   New acquisition {v[21]:,}   Repeat recurrences {v[22]:,}")
    line("  Returns / recoveries by setting and age at recovery, including incomplete follow-up")
    for j, label in enumerate(('Community <65', 'Community 65+', 'Hospital <65', 'Hospital 65+')):
        line(f"    {label:<22} {_fraction(v[49+2*j], v[48+2*j])}")
    line("  The first antibiotic day without a CDI indication after recovery changes the group from the next day.")
    for j, label in enumerate(('Before additional exposure', 'After additional exposure')):
        line(f"    {label}   {v[82+j]:,} returns   {v[84+j]:,} follow-up days")
    line("  Carriage at observed milestones (positive / assessed)")
    for j, label in enumerate(('Linked treatment start','Clinical recovery','End of linked treatment',
                               '7 days later','14 days later','28 days later','56 days later')):
        line(f"    {label:<25} {_fraction(v[33+2*j],v[32+2*j])}")
    line(f"  Concurrent prescription reviews {v[24]:,}   Drugs withdrawn {v[25]:,}")
    line(f"  Linked courses started {v[26]:,}   Treated days {v[27]:,}   For recurrences {v[28]:,}")
    line("  Completed course lengths (days)   " + '   '.join(f"{x} {v[72+i]:,}" for i,x in enumerate(BANDS)))
    line("  First linked drug, including empirical use   " +
         "   ".join(f"{label} {v[64+i]:,}" for i, label in enumerate(
             ("Vancomycin", "Fidaxomicin", "Metronidazole", "Other"))))
    line("  Linked drug-days after identification   " +
         "   ".join(f"{label} {v[68+i]:,}" for i, label in enumerate(
             ("Vancomycin", "Fidaxomicin", "Metronidazole", "Other"))))
    line("  First directed agent per course   " +
         "   ".join(f"{label} {v[86+i]:,}" for i, label in enumerate(ARMS)))
    line("  Initial directed drug and 28-day returns / eligible courses (includes incomplete follow-up).")
    line("  Treatment selection is observational. Differences cannot establish comparative effectiveness.")
    for j, label in enumerate(ARMS):
        line(f"    {label:<24} {_fraction(v[57+2*j],v[56+2*j])}")
    line("  CDI-linked drug-days                      Total    For recurrences")
    for j, drug in enumerate(DRUGS):
        if v[LINKED+j]:
            line(f"    {drug:<35} {v[LINKED+j]:>9,} {v[LINKED+len(DRUGS)+j]:>16,}")
    line("Prior exposure and subsequent symptomatic CDI. Each drug and class counts a person at most once per day.")
    line("Exposure groups overlap. The current day is excluded. Rates are crude, without adjustment for indication.")
    for j, lookback in enumerate((30,90)):
        base = 96 + 2*j*N
        line(f"  Previous {lookback} days                         Episodes      Person-days     Incidence")
        for i in [-1, *range(N)]:
            name = 'No antibiotic' if i < 0 else GROUPS[i]
            cases = v[base+i] if i >= 0 else v[0]-v[base]
            exposed = v[base+N+i] if i >= 0 else days-v[base+N]
            if not (0 <= cases <= v[0] and 0 <= exposed <= days):
                raise ValueError("Invalid CDI exposure denominator")
            if i == 1:
                line("  Individual drugs")
            if i == 1+len(DRUGS):
                line("  Drug classes (V3 codes)")
            if exposed or cases or i <= 0:
                line(f"    {name:<36} {cases:>9,} {exposed:>16,} {_rate(cases,exposed):>13}")
