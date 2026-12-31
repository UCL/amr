"""Stage 5A(ii) incidence and episode outcomes from the exact snapshot counts."""
from __future__ import annotations

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap

if __package__:
    from . import hospital_use
    from .episode_pathways import Cohort, SITES, SHARES, count
else:
    import hospital_use
    from episode_pathways import Cohort, SITES, SHARES, count

# Source counts in millions and 95% uncertainty bounds, checked against
# docs/calibration/v3/stage_5a_ii.json. These comparisons do not affect scoring.
POPULATION_2021 = 7_919_937_187
ECOLI_GI_RANGE = (2, 12)  # Judgement per 100 person-years, not a joint statistical interval.
# Key, label, organism (None = all), one-based site (None = all), outcome,
# estimate and range. The diarrhoeal E. coli sum has no joint interval.
COMPARISONS = (
    ("sgi", "Shigella · GI", "shigella_spp.", 7, "symptomatic", 426.4, 234.3, 711.4),
    ("cgi", "Campylobacter · GI", "campylobacter_jejuni", 7, "symptomatic", 291.4, 169.0, 458.6),
    ("egi", "E. coli · GI", "escherichia_coli", 7, "symptomatic", 418.0, None, None),
    ("uti", "Urinary · all organisms", None, 1, "symptomatic", 449.0, 401.0, 500.0),
    ("typhi", "Typhoid", "salmonella_enterica_serovar_typhi", None, "clinical", 7.15, 5.57, 9.23),
    ("invasive", "Invasive non-typhoidal Salmonella", "invasive_non-typhoidal_salmonella_spp.", None,
     "clinical", 0.509976, 0.413361, 0.606167),
)
NAVY, TEAL, OCHRE = "#193c56", "#058076", "#b24e1a"


def cohorts(agg, runs):
    if runs is None:
        rows = agg.get("episode_pathways", [])
        if isinstance(rows, Cohort):
            rows = [rows]
    else:
        rows = [r.get("episode_pathways") for r in runs]
    if not rows or all(r is None for r in rows):
        return []
    if any(r is None for r in rows) or len(rows) != agg.get("n_runs", len(rows)):
        raise ValueError("Cannot combine incomplete and complete episode pathway windows")
    if any(r.organisms != rows[0].organisms or r.world != rows[0].world for r in rows):
        raise ValueError("Incompatible episode pathway axes or scaling across runs")
    return rows


def _stack(cohorts):
    return np.stack([c.cells for c in cohorts]), np.array([c.years for c in cohorts])


def _name(slug):
    return slug.replace("_", " ").capitalize().replace("salmonella", "Salmonella")


def _span(values):
    v = np.asarray(values)
    v = v[np.isfinite(v)]
    if not len(v):
        return "—"
    if len(v) == 1:
        return f"{v[0]:.5g}"
    lo, mid, hi = np.percentile(v, [5, 50, 95])
    return f"{mid:.5g} ({lo:.4g}–{hi:.4g})"


def _ratios(values, n, d):
    den = count(values, d)
    return np.divide(100.0 * count(values, n), den, out=np.full(den.shape, np.nan), where=den > 0)


def _ordered(cohort, totals, years):
    rates = np.median(totals[..., 0] / years[:, None], axis=0)
    return sorted(cohort.active, key=lambda i: (-rates[i], cohort.organisms[i]))


def comparisons(cohorts):
    data, years = _stack(cohorts)
    for key, label, slug, site, metric, ref, lo, hi in COMPARISONS:
        values = data.sum(axis=1) if slug is None else data[:, cohorts[0].organisms.index(slug)]
        values = values.sum(axis=1) if site is None else values[:, site-1]
        factor = 1e8 / POPULATION_2021
        yield (key, label, 100 * count(values, metric) / years,
               ref * factor, None if lo is None else (lo * factor, hi * factor))


def _rate_axes(ax, names):
    ax.set_xscale("symlog", linthresh=.01, linscale=.8)
    ax.set_yticks(range(len(names)), names, fontsize=8.5)
    ax.set_ylim(len(names)-.45, -.65)
    ax.tick_params(axis="y", length=0)
    ax.grid(axis="x", alpha=.20)
    ax.set_axisbelow(True)
    for edge in ("top", "right", "left"):
        ax.spines[edge].set_visible(False)
    for y in range(0, len(names), 2):
        ax.axhspan(y-.48, y+.48, color="#f0f5f6", zorder=-2)
    ax.set_xticks([0,.005,.01,.1,1,10], ["0","0.005","0.01","0.1","1","10"])
    if ax.get_xlim()[1] > 20:
        ax.set_xticks([0, .005, .01, .1, 1, 10, 25], ["0", "0.005", "0.01", "0.1", "1", "10", "25"])
    ax.set_xlim(left=-.0006, right=max(11,ax.get_xlim()[1]))
    ax.set_xlabel("Episodes per 100 person-years", fontsize=9)


def _points(ax, values, y, color, symbol, label):
    lo, mid, hi = np.percentile(values, [5,50,95], axis=0)
    if len(values) > 1:
        ax.hlines(y, lo, hi, color=color, lw=1.4, zorder=2)
    ax.scatter(mid, y, s=23, color=color, marker=symbol, label=label, zorder=3)


def historical_genitalium_rows(register):
    """Identify the original incidence bounds that Figure 13 widens for display."""
    return (register.target_family.eq("infection_incidence")
            & register.target_key.eq("mycoplasma genitalium")
            & register.source_id.eq("canonical_target_note_source_unresolved")
            & register.central_value.eq(.004)
            & register.plausible_lower.eq(.002) & register.plausible_upper.eq(.008))


def incidence_display_register(register):
    """Widen only the historical M. genitalium range for display, never for scoring."""
    selected = historical_genitalium_rows(register)
    if not selected.any():
        return register
    table = register.copy()
    # Proportions in the registry. The chart and its footnote use rates per 100.
    table.loc[selected, "plausible_lower"] = table.loc[selected, "central_value"] / 10
    table.loc[selected, "plausible_upper"] = table.loc[selected, "central_value"] * 10
    table.loc[selected, "provenance_class"] = "expert_best_guess_placeholder"
    table.loc[selected, "interval_kind"] = "expert_plausible_range"
    table.loc[selected, "source_id"] = "m_genitalium_incidence_assumption"
    table.loc[selected, "range_method"] = "One tenth to ten times the historical point"
    table.loc[selected, "rationale"] = "Global incidence is uncertain. See Figure 13 and section 12.1."
    table.loc[selected, "last_reviewed"] = "2026-12-31"
    return table


def incidence_references(register):
    """Read the verified annual proportions as rates per 100 person-years."""
    if register is None:
        return {}
    register = incidence_display_register(register)
    selected = register.loc[register.target_family.eq("infection_incidence")]
    references = {}
    for r in selected.itertuples(index=False):
        slug = r.target_key.strip().lower().replace(" ", "_")
        if slug == "escherichia_coli" and r.target_set_version != "paper-5B":
            # The historical estimate covers ETEC diarrhoea alone.
            continue
        if slug in references:
            raise ValueError(f"Duplicate incidence reference for {slug}")
        point, low, high = (100 * float(x) for x in
                            (r.central_value, r.plausible_lower, r.plausible_upper))
        if r.unit != "proportion" or not (0 <= low <= point <= high and np.isfinite(high)):
            raise ValueError(f"Invalid incidence range or unit for {slug}")
        provisional = r.provenance_class == "expert_best_guess_placeholder"
        references[slug] = (point, low, high, provisional)
    return references


def _plot_incidence_references(ax, estimates):
    """Keep the reference whiskers on their own line below the two simulated rates."""
    for weaker, shade, label in ((False, "#62676b", "Review-informed estimate"),
                                 (True, "#acafb2", "Provisional assumption")):
        points = [(i + .26, value) for i, value in enumerate(estimates)
                  if value is not None and value[3] == weaker]
        if not points:
            continue
        y, x, lo, hi = np.array([(y, x, lo, hi) for y, (x, lo, hi, _) in points]).T
        ax.errorbar(x, y, xerr=[x - lo, hi - x], fmt="D", color=shade, markersize=4,
                    elinewidth=1.3, capsize=2, label=label, zorder=3)


def figure13(cohorts, references=None):
    cube, years = _stack(cohorts)
    totals = cube.sum(axis=2)
    first = cohorts[0]
    order = _ordered(first, totals, years)
    estimates = [(references or {}).get(first.organisms[b]) for b in order]
    has_references = any(estimates)
    fig, ax = plt.subplots(figsize=(13, 14))
    fig.subplots_adjust(left=.30, right=.97, top=.91, bottom=.05)
    fig.suptitle("Figure 13. Annual infection incidence by bacterium, 2022–2025",
                 fontsize=15, fontweight="bold", color=NAVY, y=.985)
    ax.set_title("New acquisitions and episodes that developed symptoms", loc="left",
                 pad=31, fontsize=11, fontweight="bold")
    labels = [_name(first.organisms[b]) for b in order]
    y = np.arange(len(order))
    acq = 100 * totals[:, order, 0] / years[:, None]
    sym = 100 * totals[:, order, 1] / years[:, None]
    _points(ax, acq, y - (.26 if has_references else .14), NAVY, "o", "All acquisitions")
    _points(ax, sym, y if has_references else y + .14, TEAL, "s", "Ever symptomatic")
    if has_references:
        _plot_incidence_references(ax, estimates)
    _rate_axes(ax, labels)
    ax.legend(loc="lower left", bbox_to_anchor=(0,1), ncol=4 if has_references else 2,
              frameon=False, fontsize=8.5, columnspacing=1.3, handletextpad=.4)
    table = pd.DataFrame([{"Bacterium": label, "Acquired / 100": _span(acq[:, i]),
                           "Symptomatic / 100": _span(sym[:, i]),
                           "Ever symptomatic (%)": _span(_ratios(totals[:,b], "symptomatic", "acquired"))}
                          for i,(b,label) in enumerate(zip(order, labels))])
    if has_references:
        table["Review-informed estimate / 100"] = [
            f"{r[0]:.5g}" if r else "—" for r in estimates]
        table["Plausible range / 100"] = [
            f"{r[1]:.5g}–{r[2]:.5g}" if r else "—" for r in estimates]
        table["Basis"] = [
            "No matched estimate" if not r else
            "Provisional modelling assumption" if r[3] else "Review-informed estimate"
            for r in estimates]
    return fig, table


def clinical_notes(cohorts):
    """Describe the six comparisons using the same episode definitions as the chart."""
    def rate(value):
        return np.format_float_positional(value, precision=3, fractional=False, trim="-")

    def comparison(values, estimate, bounds):
        model = rate(values[0]) if len(values) == 1 else _span(values)
        interval = f" ({rate(bounds[0])}–{rate(bounds[1])})" if bounds else ""
        return f"{model} in the model compared with {rate(estimate)}{interval}"

    values = {key: comparison(model, ref, bounds)
              for key, _, model, ref, bounds in comparisons(cohorts)}
    return [
        "<strong>Gastrointestinal illness.</strong> For symptomatic episodes the Shigella rate was "
        f"{values['sgi']}. For C. jejuni it was {values['cgi']}. The Campylobacter estimate "
        "covers several species. For diarrhoeal E. coli the rate was "
        f"{values['egi']}. For the four diarrhoeal groups together we use "
        f"{ECOLI_GI_RANGE[0]}–{ECOLI_GI_RANGE[1]} per 100 "
        "as a broad judgement range. The study gives no joint uncertainty interval. "
        "This estimate applies only to gastrointestinal illness.",
        "<strong>Urinary infections.</strong> Across all organisms the symptomatic rate was "
        f"{values['uti']}. The reference covers all causes.",
        "<strong>Enteric fever and invasive disease.</strong> Counting episodes with symptoms or "
        f"sepsis once across all primary sites, the typhoid rate was {values['typhi']}. "
        f"For invasive non-typhoidal Salmonella it was {values['invasive']}.",
    ]


def absolute_outcomes(cohorts):
    """Median annual counts scaled to the common world population, including deaths."""
    cube, years = _stack(cohorts)
    first = cohorts[0]
    rows = []
    def append(name, x):
        row = {"Group": name}
        for label, key in (("Acquisitions", "acquired"), ("Symptoms", "symptomatic"),
                           ("Severe", "severe"), ("Contact", "attended"), ("Treated", "prescribed"),
                           ("Hospital acquired", "hospital_acquired"), ("New admission", "admitted"),
                           ("Sepsis", "sepsis"), ("Deaths", "deaths"),
                           ("Sepsis death", "death_sepsis"), ("Other infection death", "death_infection"),
                           ("Background death", "death_background"), ("Toxicity death", "death_toxicity")):
            row[label] = _span(count(x, key) * first.world / years / 1e6)
        rows.append(row)

    append("All episodes", cube.sum(axis=(1, 2)))
    for j, site in enumerate(SITES):
        append(site, cube[:, :, j].sum(axis=1))
    for b in _ordered(first, cube.sum(axis=2), years):
        append(_name(first.organisms[b]), cube[:, b].sum(axis=1))
    return pd.DataFrame(rows)


def _clinical_checks(axis, cohorts):
    """Show observed proportions and judgement ranges on a common percentage scale."""
    labels = []
    for i, (check, valid, low, centre, high) in enumerate(hospital_use.comparisons(cohorts)):
        ref = check.reference
        n = len(valid)
        size = (f"{valid[0][0]:,}/{valid[0][1]:,}" if n else "no denominator") if len(cohorts) == 1 else f"{n} runs"
        labels.append(f"{check.label}   ({size})")
        axis.plot([ref.lower, ref.upper], [i, i], color="#b6b9bc", lw=7,
                  solid_capstyle="butt", label="Plausible range" if i == 0 else None)
        axis.scatter(ref.point, i, color="#4a5157", marker="D", s=28, zorder=3,
                     label="Review-informed estimate" if i == 0 else None)
        if n:
            if n > 1:
                axis.plot([low, high], [i + .22, i + .22], color=TEAL, lw=1.5)
            axis.scatter(centre, i + .22, color=TEAL, s=34, zorder=4)
            axis.text(102, i + .12, f"{centre:.1f}%", va="center", fontsize=9, color=NAVY)
        else:
            axis.text(102, i + .12, "n/a", va="center", fontsize=9)
    axis.scatter([], [], color=TEAL, s=34, label="Simulation median" if len(cohorts) > 1 else "Simulation")
    axis.set(yticks=range(len(labels)), yticklabels=labels, ylim=(len(labels) - .3, -.5),
             xlim=(-1, 101), xticks=np.arange(0, 101, 10), xlabel="Percentage of eligible episodes")
    axis.tick_params(labelsize=9, length=0, pad=6)
    axis.set_axisbelow(True)
    axis.grid(axis="x", color="#e3e7ea", lw=.7)
    axis.spines[["top", "bottom", "left", "right"]].set_visible(False)
    axis.legend(loc="lower center", bbox_to_anchor=(.5, 1.01), ncol=3, frameon=False, fontsize=9)


def _hospital_ranges(axis, values, estimates):
    """Align the same all-episode percentages with their own heatmap rows."""
    axis.set(xlim=(-3, 103), ylim=(len(values) - .5, -.5),
             xticks=[0, 25, 50, 75, 100], yticks=[])
    axis.set_title("Acquired in hospital (%)", fontsize=10, color=NAVY, pad=21)
    axis.tick_params(axis="x", labelsize=8, length=0)
    axis.xaxis.tick_top()
    axis.grid(axis="x", alpha=.20)
    axis.set_axisbelow(True)
    for i, (obs, est) in enumerate(zip(values, estimates)):
        if i % 2 == 0:
            axis.axhspan(i - .5, i + .5, color="#f0f5f6", zorder=-2)
        if est is not None:
            axis.hlines(i + .12, est.low, est.high, color="#9da4a9", lw=2)
            axis.plot(est.point, i + .12, "D", color="#686f74", ms=4)
        if np.isfinite(obs):
            axis.plot(obs, i - .12, "o", color="#8c284c", ms=4)
    for spine in axis.spines.values():
        spine.set_visible(False)


def clinical_pathways(cohorts, *, title, hospital_estimates=None):
    cube, years = _stack(cohorts)
    totals = cube.sum(axis=2)
    first=cohorts[0]
    order=_ordered(first, totals, years)
    labels=[_name(first.organisms[b]) for b in order]
    shares = (("Hospital acquired", "hospital_acquired", "acquired"), *SHARES)
    values=np.stack([_ratios(totals[:,order],n,d) for _,n,d in shares],axis=2)
    matrix=np.full(values.shape[1:],np.nan)
    for i,j in np.ndindex(matrix.shape):
        valid=values[:,i,j]
        if np.isfinite(valid).any():
            matrix[i,j]=np.nanmedian(valid)
    fig = plt.figure(figsize=(15.6 if hospital_estimates else 12.4, 19.5))
    ax = fig.add_axes([.275, .305, .50, .63] if hospital_estimates else [.345, .305, .635, .63])
    if hospital_estimates:
        estimates = [hospital_estimates.get(first.organisms[b].replace("_", " ")) for b in order]
        _hospital_ranges(fig.add_axes([.795, .305, .186, .63]), matrix[:, 0], estimates)
        fig.text(.835, .959, "● Simulation", ha="center", fontsize=8.5, color="#8c284c")
        fig.text(.928, .959, "◆ Estimate and range", ha="center", fontsize=8.5, color="#555d62")
    fig.suptitle(title,
                 y=.985,fontsize=15,fontweight="bold",color=NAVY)
    fig.text(.5,.958,"Numbers in brackets are acquisition counts (median across runs). Outcomes overlap.",
             ha="center",fontsize=10,color=NAVY)
    cmap=LinearSegmentedColormap.from_list("proportion",["#f1f8f8","#9ddbd0","#2d938b","#074959"])
    cmap.set_bad("#e9e9eb")
    ax.imshow(matrix,aspect="auto",cmap=cmap,vmin=0,vmax=100,interpolation="nearest")
    headings = [label.replace("Hospital acquired", "Hospital\nacquired") for label, _, _ in shares]
    ax.set_xticks(range(len(shares)), headings, fontsize=9, fontweight="bold")
    ax.xaxis.tick_top()
    # Make small denominators visible on the chart itself.
    axis_labels = [f"{name}  ({np.median(totals[:,b,0]):,.5g})" for name, b in zip(labels, order)]
    ax.set_yticks(range(len(order)),axis_labels,fontsize=8.7)
    ax.tick_params(length=0,pad=6)
    for i,j in np.ndindex(matrix.shape):
        value=matrix[i,j]
        label="—" if not np.isfinite(value) else ("<0.1" if 0<value<.1 else f"{value:.1f}")
        ax.text(j,i,label,ha="center",va="center",fontsize=8.5,
                color="white" if value>=65 else NAVY)
    for spine in ax.spines.values():
        spine.set_visible(False)
    fig.text(.5,.288,"Hospital acquisition and symptoms use all acquisitions. Admission uses symptomatic community acquisitions.",
             ha="center",fontsize=9)
    fig.text(.5,.275,"Other percentages use symptomatic episodes. A dash means no denominator. Death can have another cause.",
             ha="center",fontsize=9)
    fig.text(.5, .245, "Clinical severity and first hospital admission", ha="center",
             fontsize=13, fontweight="bold", color=NAVY)
    _clinical_checks(fig.add_axes([.345, .061, .58, .147]), cohorts)
    fig.text(.5, .016, "GI means gastrointestinal. Grey ranges are clinical judgements. "
             + ("Teal lines show 5th–95th percentiles across contributing runs."
                if len(cohorts) > 1 else "Brackets give observed events / eligible episodes."),
             ha="center", fontsize=9)
    def record(name, x):
        row={"Group":name,"Acquisitions":_span(count(x,"acquired")),
             "Symptomatic n":_span(count(x,"symptomatic")),
             "Symptomatic community n":_span(count(x,"symptomatic_community"))}
        for title,n,d in shares:
            row[title+" (%)"]=_span(_ratios(x,n,d))
        row["Still open"]=_span(count(x,"open"))
        return row
    orgs=pd.DataFrame([record(labels[i],totals[:,b]) for i,b in enumerate(order)])
    if hospital_estimates:
        orgs["Hospital acquisition estimate (%)"] = [
            f"{r.point:g} ({r.low:g}–{r.high:g})" if r else "—" for r in estimates]
    sites=pd.DataFrame([record(site,cube[:,:,i].sum(axis=1)) for i,site in enumerate(SITES)])
    pairs=pd.DataFrame([record(f"{labels[i]} · {s}",cube[:,b,j])
                        for i,b in enumerate(order) for j,s in enumerate(SITES) if cube[:,b,j,0].any()])
    return fig,orgs,sites,pairs
