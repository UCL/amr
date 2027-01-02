#!/usr/bin/env python3
"""Grouped AMR figures 1–12 for the selected simulation and policies."""

import gc
from copy import copy

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')  # Use non-interactive backend to reduce memory
import matplotlib.pyplot as plt
import matplotlib.cm as cm
from matplotlib.lines import Line2D
from pathlib import Path
from typing import Optional

# Import from the modular system
from ..utils import activity_pairs, safe_divide, normalize_policy_identifier_list, coerce_policy_identifier
from ..config import PlotConfig
from ..plot_provenance import check_run_rows, single_policy_plot_rows
from ..calibration_summary import (
    get_resistance_benchmark_table,
    _infection_benchmark_pairs,
    _canonicalize_bacteria_slug,
    _normalize_drug_slug,
    _slugify_value,
)


def _grouped_figure_path(fig_number: int, config: PlotConfig, run_identifier: Optional[str]) -> Path:
    """Return the output path for a grouped figure, suffixing the run id when available."""
    suffix = f"_{run_identifier}" if run_identifier else ""
    extension = getattr(config, "figure_format", "png") or "png"
    extension = extension if extension.startswith('.') else f".{extension}"
    return config.output_dir / f"grouped_figure_{fig_number}{suffix}{extension}"


def selected_grouped_paths(config, run_identifier):
    """Return the paths selected for this output directory and policy."""
    return {_grouped_figure_path(number, config, run_identifier) for number in range(1, 13)
            if getattr(config, f"create_grouped_figure_{number}")}


def create_grouped_plots(df, config=None, run_identifier: Optional[str] = None):
    """
    Create grouped plots for a single run. With multiple policies, stacked
    figures go into policy-specific subdirectories. Other figures overlay
    distinct policy lines at the usual output path.
    
    Args:
        df: DataFrame with simulation data
        config: PlotConfig instance with plot settings and output configuration
    """
    if config is None:
        config = PlotConfig()

    run_identifier = run_identifier or getattr(config, 'simulation_run_id', None)

    if not getattr(config, 'grouped_plots', True):
        # Respect caller configuration even if this function is invoked directly
        return
    
    check_run_rows(df)
    if not isinstance(df.index, pd.RangeIndex) or (len(df.index) > 0 and df.index[0] != 0):
        df = df.reset_index(drop=True)

    if "policy_option" not in df or df["policy_option"].nunique(dropna=False) <= 1:
        return _render_grouped_plots(single_policy_plot_rows(df), config, run_identifier)

    # Historical CSVs can interleave policies. Sort the narrow time series
    # once and reuse its row indices across the wide benchmark columns.
    policies = pd.to_numeric(df["policy_option"], errors="coerce")
    if policies.isna().any() or not (np.isfinite(policies) & policies.eq(np.floor(policies))).all():
        raise ValueError("Expected integer policy identifiers")
    df = df.copy(deep=False)
    df["policy_option"] = policies
    requested = normalize_policy_identifier_list(getattr(config, "policies_to_plot", None))
    if requested is not None:
        selected = policies.isin(requested)
        if not selected.any():
            raise ValueError(f"Requested policies are absent from the data: {requested}")
        if not selected.all():
            df = df.loc[selected].reset_index(drop=True)

    clock = "time_step" if "time_step" in df else "time_in_years"
    times = pd.to_numeric(df[clock])
    if times.isna().any() or not np.isfinite(times).all():
        raise ValueError(f"Expected finite {clock} values for policy ordering")
    times = times.sort_values(kind="stable")
    policy_rows = {int(key): part.index for key, part in times.groupby(df["policy_option"])}
    if len(policy_rows) == 1:
        rows = next(iter(policy_rows.values()))
        return _render_grouped_plots(df.loc[rows].reset_index(drop=True), config, run_identifier)

    # Stacked areas require a single history. Keep the legacy policy folders
    # for these figures and overlay the other figures at the usual path.
    stacked = {5, 8, 9}
    enabled = {i for i in range(1, 13) if getattr(config, f"create_grouped_figure_{i}")}
    if enabled - stacked:
        overlay = copy(config)
        for i in stacked:
            setattr(overlay, f"create_grouped_figure_{i}", False)
        _render_grouped_plots(df, overlay, run_identifier, policy_rows.values())
    if enabled & stacked:
        separate = copy(config)
        for i in enabled - stacked:
            setattr(separate, f"create_grouped_figure_{i}", False)
        for policy, rows in policy_rows.items():
            separate.output_dir = config.output_dir / f"policy_{policy}"
            separate.policies_to_plot = [policy]
            _render_grouped_plots(df.loc[rows].reset_index(drop=True), separate, run_identifier)


def _render_grouped_plots(df, config, run_identifier, policy_rows=()):
    # Dynamically determine figure size
    try:
        import tkinter as tk
        root = tk.Tk()
        root.withdraw()
        SCREEN_W = root.winfo_screenwidth()
        SCREEN_H = root.winfo_screenheight()
        root.destroy()
        FIG_W = int(SCREEN_W * 0.8 / 96)  # inches (assuming 96 dpi)
        FIG_H = int(SCREEN_H * 0.8 / 96)
    except Exception:
        FIG_W, FIG_H = 16, 10  # fallback
    
    # Setup plot style
    plt.style.use('seaborn-v0_8')
    
    # Create output directory if it doesn't exist
    config.output_dir.mkdir(parents=True, exist_ok=True)

    size = (FIG_W, FIG_H)
    handled = False
    if not policy_rows:
        from .grouped_render import render_independent_figures

        handled = render_independent_figures(df, config, run_identifier, size)
    if not handled:
        _draw(df, config, run_identifier, size, plt.savefig, policy_rows)
    from ..node_analysis_protocol import verified_plot_source
    if verified_plot_source.get() is not None:
        from .detail_render import check_chart
        for path in selected_grouped_paths(config, run_identifier):
            if path.suffix.lower() == ".png":
                check_chart(path)
            elif path.is_symlink() or not path.is_file() or not path.stat().st_size:
                raise ValueError("Missing or empty grouped figure")
    print("[OK] Grouped plots (1-12) creation completed")


def _trailing_counts(values, primary, expanded):
    """Both trailing sums share one exact prefix, including the partial first year."""
    prefix = values.cumsum()
    annual = prefix.copy()
    annual[primary:] -= prefix[:-primary]
    if expanded == primary:
        return annual, annual
    longer = prefix.copy()
    longer[expanded:] -= prefix[:-expanded]
    return annual, longer


def _native_pair_percentages(df, entries, windows=None):
    """Figure 12 daily volume and pair mean, or only the trailing benchmark mean.

    Stream native counts in plot order, holding only the current denominator.
    Return None to use the general pandas calculations for other inputs.
    """
    rows = len(df)
    if (not entries or not 1 <= rows <= 65536 or not df.columns.is_unique
            or not df.index.identical(pd.RangeIndex(rows))):
        return None

    # Every daily total (including repeated denominators), time prefix and
    # intermediate sum must be exact in both int64 and the pandas float64 path.
    limit = 2**53 // max(rows, len(entries))

    def counts(name):
        column = df[name]
        if (not isinstance(column.dtype, pd.ArrowDtype) or column.dtype.kind != "i"
                or column.array.__arrow_array__().null_count):
            return None
        values = np.asarray(column)
        if values.dtype != np.dtype("int64") or values.min() < 0 or values.max() > limit:
            return None
        return values

    if windows is None:
        resistant = np.zeros(rows, dtype=np.int64)
        infected = np.zeros(rows, dtype=np.int64)
    else:
        primary, expanded, threshold = windows
    total = np.zeros(rows, dtype=float)
    samples = np.zeros(rows, dtype=float)
    previous = None
    for entry in entries:
        numerator = counts(entry["numerator_col"])
        if numerator is None:
            return None
        name = entry["denominator_col"]
        if name != previous:
            denominator = counts(name)
            if denominator is None:
                return None
            previous = name
            if windows is not None:
                denominator, longer = _trailing_counts(denominator, primary, expanded)
                # Complete nonnegative counts imply a missing percentage only
                # for zero observations. A larger window must then be nonempty.
                expand = (denominator < threshold) & (longer > denominator)
                np.copyto(denominator, longer, where=expand)

        if windows is None:
            resistant += numerator
            infected += denominator
        else:
            numerator, longer = _trailing_counts(numerator, primary, expanded)
            np.copyto(numerator, longer, where=expand)

        # Round each percentage before adding it, in exactly the original
        # pair order. Never reduce a matrix along a reordered floating axis.
        percentage = safe_divide(numerator, denominator) * 100.0
        valid = denominator > 0
        np.add(total, percentage, out=total, where=valid)
        samples += valid

    volume = safe_divide(resistant, infected) * 100.0 if windows is None else None
    return volume, safe_divide(total, samples)


def _draw(df, config, run_identifier, size, savefig, policy_rows=(), *, before_last=None, benchmark=None, native_reductions=False):
    FIG_W, FIG_H = size
    SMOOTHING_WINDOW_DAYS = getattr(config, 'smoothing_window_days', 1095)
    PLOT_DPI = config.dpi
    PLOT_BBOX = 'tight'

    POLICY_LINESTYLES = {
        0: '-',  # Baseline policy shown as solid
        1: ':',  # Policy 1 as dotted
        2: '--',  # Policy 2 as dashed
    }
    raw_policy_setting = getattr(config, 'policies_to_plot', None)
    normalized_policy_setting = normalize_policy_identifier_list(raw_policy_setting)
    allow_extra_policies = normalized_policy_setting is None
    POLICIES_TO_PLOT = normalized_policy_setting or [0, 1, 2]

    def _policy_linestyle(policy_value):
        """Resolve requested linestyle for a policy identifier."""
        if policy_value is None:
            return '-'

        numeric = coerce_policy_identifier(policy_value)
        if numeric in POLICY_LINESTYLES:
            return POLICY_LINESTYLES[numeric]
        return '-'

    def _policy_sort_key(policy_value):
        """Ensure consistent ordering: policy 0, then 1, then 2, then others."""
        numeric = coerce_policy_identifier(policy_value)
        if numeric is None:
            return (3, str(policy_value))
        order_bucket = {0: 0, 1: 1, 2: 2}.get(numeric, 3)
        return (order_bucket, numeric)

    def _policy_label(policy_value):
        numeric = coerce_policy_identifier(policy_value)
        if numeric is not None:
            return f"Policy {numeric}"
        if policy_value is None or (isinstance(policy_value, float) and np.isnan(policy_value)):
            return 'Policy ?'
        return str(policy_value)

    def plot_segmented_series(
        ax,
        value_col=None,
        *,
        color,
        label=None,
        min_year=None,
        already_smoothed=False,
        series=None,
        separate_policy_labels=True,
    ):
        """Plot a series with optional smoothing, splitting and labeling by policy."""
        if series is not None:
            data_series = pd.Series(series, index=df.index)
        else:
            if value_col is None or value_col not in df.columns:
                return False
            data_series = df[value_col]

        if 'time_in_years' not in df.columns:
            return False

        if 'policy_option' in df.columns:
            # PERFORMANCE: Only filter on policy_option column, not entire 31k-column DataFrame
            policy_col = df['policy_option']
            available_policies = policy_col.dropna().unique().tolist()
            groups = []
            for policy_value in POLICIES_TO_PLOT:
                if policy_value in available_policies:
                    mask = policy_col == policy_value
                    groups.append((policy_value, mask))

            if allow_extra_policies:
                extra_policies = [
                    value for value in available_policies if value not in POLICIES_TO_PLOT
                ]
                for policy_value in sorted(extra_policies, key=_policy_sort_key):
                    mask = policy_col == policy_value
                    groups.append((policy_value, mask))

            if not groups:
                groups = [(None, None)]  # None mask means use all rows
        else:
            groups = [(None, None)]

        label_used = False
        plotted = False

        for policy_value, mask in groups:
            # PERFORMANCE: Use mask to filter only the columns we need, not entire 31k-column DataFrame
            if mask is not None:
                group_indices = df.index[mask]
            else:
                group_indices = df.index
            
            if len(group_indices) == 0:
                continue

            # Only extract the minimal columns we need
            segment = pd.DataFrame({
                'time_in_years': df.loc[group_indices, 'time_in_years']
            }, index=group_indices)
            
            if min_year is not None:
                segment = segment[segment['time_in_years'] >= min_year]
            if segment.empty:
                continue

            segment = segment.sort_values('time_in_years')
            values = data_series.reindex(segment.index)
            if values.dropna().empty:
                continue

            if already_smoothed:
                series_to_plot = values
            else:
                series_to_plot = (
                    pd.Series(values)
                    .rolling(window=SMOOTHING_WINDOW_DAYS, min_periods=1, center=True)
                    .mean()
                )

            if separate_policy_labels and policy_value is not None:
                line_label = f"{label or value_col or 'Series'} – {_policy_label(policy_value)}"
            else:
                line_label = label if not label_used else None

            # Handle color if it's a dict mapping policy to color
            if isinstance(color, dict):
                num_policy = coerce_policy_identifier(policy_value)
                c = color.get(num_policy, color.get(None, 'black'))
            else:
                c = color

            ax.plot(
                segment['time_in_years'],
                series_to_plot,
                color=c,
                linewidth=2,
                linestyle=_policy_linestyle(policy_value),
                label=line_label,
            )
            label_used = label_used or line_label is not None
            plotted = True

        return plotted

    def sum_rows(column_list):
        """Row-wise sum that avoids building enormous intermediate frames."""
        if not column_list:
            return pd.Series(np.nan, index=df.index)

        valid_columns = [col for col in column_list if col in df.columns]
        if not valid_columns:
            return pd.Series(np.nan, index=df.index)

        SMALL_BATCH_THRESHOLD = 256
        if len(valid_columns) <= SMALL_BATCH_THRESHOLD:
            return df[valid_columns].sum(axis=1, min_count=1)

        chunk_size = SMALL_BATCH_THRESHOLD
        running_total = pd.Series(0.0, index=df.index)
        valid_mask = pd.Series(False, index=df.index)

        for start in range(0, len(valid_columns), chunk_size):
            chunk_cols = valid_columns[start:start + chunk_size]
            chunk_sum = df[chunk_cols].sum(axis=1, min_count=1)
            current_mask = chunk_sum.notna()
            valid_mask = valid_mask | current_mask
            running_total = running_total.add(chunk_sum.fillna(0), fill_value=0)

        running_total.loc[~valid_mask] = np.nan
        return running_total

    if config.create_grouped_figure_1:
        fig1, axes1 = plt.subplots(2, 2, figsize=(FIG_W, FIG_H))
        axes1 = axes1.flatten()
        fig1.suptitle('Figure 1: Population, Sepsis Onsets, Hospitalization, Resistance', fontsize=16, fontweight='bold', y=0.95)

        # 1. Living Population Over Time
        if 'total_population' in df.columns:
            if plot_segmented_series(
                axes1[0],
                'total_population',
                color='b',
                label='Living Population',
            ):
                axes1[0].set_title('Living Population Over Time')
                axes1[0].set_ylabel('Count')
                axes1[0].set_ylim(bottom=0)
                axes1[0].grid(True, alpha=0.3)
            else:
                axes1[0].text(0.5, 0.5, 'Population data not available', ha='center', va='center')
                axes1[0].set_axis_off()
        else:
            axes1[0].text(0.5, 0.5, 'Population data not available', ha='center', va='center')
            axes1[0].set_axis_off()
        
        # 2. Daily sepsis onset proxy by bacterium.
        onset = '_sepsis_onset_events'
        if not any(col.endswith(onset) for col in df.columns):
            onset = '_new_sepsis_cases'
        sepsis_cols = [col for col in df.columns if col.endswith(onset)]
        if sepsis_cols:
            # Get all bacteria with their total new sepsis cases
            bacteria_totals = []
            for col in sepsis_cols:
                bacteria_name = col.removesuffix(onset)
                total_cases = df[col].sum()
                bacteria_totals.append((bacteria_name, total_cases, col))
            
            # Sort by total cases (highest first)
            bacteria_totals.sort(key=lambda x: x[1], reverse=True)
            
            # Generate enough colors for all bacteria using matplotlib colormap
            n_bacteria = len(bacteria_totals)
            colors = cm.tab20(np.linspace(0, 1, min(20, n_bacteria)))  # Use tab20 colormap
            if n_bacteria > 20:
                # Add more colors from other colormaps for bacteria beyond 20
                extra_colors = cm.tab20b(np.linspace(0, 1, min(20, n_bacteria-20)))
                colors = np.vstack([colors, extra_colors])
            if n_bacteria > 40:
                # Add even more colors if needed
                extra_colors2 = cm.tab20c(np.linspace(0, 1, n_bacteria-40))
                colors = np.vstack([colors, extra_colors2])
            
            for i, (bacteria_name, total_cases, col) in enumerate(bacteria_totals):
                current_infected_col = f"{bacteria_name}_currently_infected"
                current_sepsis_col = f"{bacteria_name}_number_with_sepsis"
                
                if all(c in df.columns for c in [current_infected_col, current_sepsis_col]):
                    # Keep the legacy proxy. End-of-day sepsis flags can include
                    # fading infections absent from the active infection count.
                    difference = df[current_infected_col] - df[current_sepsis_col]
                    onset_ratio = safe_divide(df[col], difference.where(difference > 0))

                    # Clean bacteria name for legend
                    clean_name = bacteria_name.replace('_', ' ').title()
                    plot_segmented_series(
                        axes1[1],
                        series=onset_ratio,
                        color=colors[i % len(colors)],
                        label=f"{clean_name} ({total_cases})",
                        separate_policy_labels=False,
                    )

        axes1[1].set_title('Daily sepsis onset proxy by bacterium\nDenominator = active infections − sepsis flags')
        if axes1[1].lines:
            axes1[1].set_ylabel('Onsets / positive difference')
            axes1[1].set_ylim(bottom=0)
            axes1[1].ticklabel_format(style='scientific', axis='y', scilimits=(-4, -4))
            axes1[1].legend(bbox_to_anchor=(1.02, 1), loc='upper left', fontsize=6,
                            ncol=1, framealpha=0.9)
            axes1[1].grid(True, alpha=0.3)
        else:
            axes1[1].text(0.5, 0.5, 'No valid sepsis onset ratios', ha='center', va='center')
            axes1[1].set_axis_off()

        # 3. Hospitalized & Immunosuppressed as Proportions
        hospital_series = safe_divide(df['number_in_hospital'], df['total_population'], default=np.nan)
        immunosuppressed_series = safe_divide(df['number_severely_immunosuppressed'], df['total_population'], default=np.nan)

        hospital_plotted = plot_segmented_series(
            axes1[2],
            series=pd.Series(hospital_series, index=df.index),
            color='navy',
            label='In Hospital',
        )
        immuno_plotted = plot_segmented_series(
            axes1[2],
            series=pd.Series(immunosuppressed_series, index=df.index),
            color='crimson',
            label='Severely Immunosuppressed',
        )
        if hospital_plotted or immuno_plotted:
            axes1[2].set_title('Hospitalized & Immunosuppressed\n(Proportion of Population)')
            axes1[2].set_ylabel('Proportion of Population')
            axes1[2].set_ylim(bottom=0)
            axes1[2].legend(fontsize=8)
            axes1[2].grid(True, alpha=0.3)
        else:
            axes1[2].text(0.5, 0.5, 'Hospitalization data not available', ha='center', va='center')
            axes1[2].set_axis_off()
        
        # Resistance and clinical infection counts have different organism
        # coverage. Their ratio is descriptive and can legitimately exceed one.
        if 'resistance_among_infected' in df.columns:
            if plot_segmented_series(
                axes1[3],
                'resistance_among_infected',
                color='purple',
                label='Resistance Among Infected',
            ):
                tb_columns = {
                    'mdr_mycobacterium_tuberculosis_currently_infected',
                    'mdr_mycobacterium_tuberculosis_resistant_infected_carrier_count',
                    'mdr_mycobacterium_tuberculosis_resistant_infected_non_carrier_count',
                }
                title = 'Resistance / clinical infections (proxy)'
                if tb_columns.issubset(df.columns):
                    title += '\nMDR-TB counts subtracted'
                axes1[3].set_title(title)
                axes1[3].set_ylabel('Ratio')
                axes1[3].set_ylim(bottom=0)
                axes1[3].grid(True, alpha=0.3)
            else:
                axes1[3].text(0.5, 0.5, 'Data not available', ha='center', va='center')
                axes1[3].set_axis_off()
        else:
            axes1[3].text(0.5, 0.5, 'Data not available', ha='center', va='center')
            axes1[3].set_axis_off()
            
        plt.tight_layout(rect=[0, 0, 1, 0.92])
        plt.subplots_adjust(hspace=0.75, wspace=0.4)  # Increase vertical space significantly
        figure_path = _grouped_figure_path(1, config, run_identifier)
        savefig(figure_path, dpi=PLOT_DPI, bbox_inches=PLOT_BBOX)
        plt.close('all')  # Close all figures to free memory
        del fig1, axes1
        gc.collect()  # Force garbage collection to reclaim memory
        print(f"[OK] Grouped figure 1 saved as '{figure_path.name}'")

    # --- Figure 2: New Infections, Durations, Sepsis, Past-Year Deaths ---
    if config.create_grouped_figure_2:
        fig2, axes2 = plt.subplots(2, 2, figsize=(FIG_W, FIG_H))
        axes2 = axes2.flatten()
        fig2.suptitle('Grouped Figure 2: New Infections, Durations, Sepsis, Past-Year Deaths', fontsize=16)
        
        # The rolling count can include the same person on different days.
        acquisition_rate = None
        if 'infection_acquisition_people_past_year' in df and 'total_population' in df:
            acquisition_rate = safe_divide(df['infection_acquisition_people_past_year'], df['total_population'])
        if plot_segmented_series(
            axes2[0],
            'newly_infected_past_year_proportion',
            series=acquisition_rate,
            color='teal',
            min_year=1.0,
        ):
            axes2[0].set_title('Infection acquisitions over the past year\n(people counted once per acquisition day)')
            axes2[0].set_ylabel('Acquisition days per living person')
            axes2[0].set_ylim(bottom=0)
            axes2[0].set_xlim(left=0)
            axes2[0].grid(True, alpha=0.3)
        else:
            axes2[0].text(0.5, 0.5, 'Data not available', ha='center', va='center')
            axes2[0].set_title('Infection acquisitions over the past year\n(people counted once per acquisition day)')
            axes2[0].set_axis_off()
            
        # 2. Proportion of Population Currently Infected
        if plot_segmented_series(axes2[1], 'infection_proportion', color='darkgreen'):
            axes2[1].set_xlabel('Time (Years)')
            axes2[1].set_ylabel('Proportion of Population')
            axes2[1].set_title('Proportion of Population Currently Infected (excl. H. pylori)')
            axes2[1].set_ylim(bottom=0)
            axes2[1].grid(True, alpha=0.3)
        else:
            axes2[1].text(0.5, 0.5, 'Data not available', ha='center', va='center')
            axes2[1].set_title('Proportion of Population Currently Infected (excl. H. pylori)')
            axes2[1].set_axis_off()
            
        # 3. Sepsis Proportion (if available)
        if plot_segmented_series(
            axes2[2],
            'sepsis_among_infected_proportion',
            color='red',
        ):
            axes2[2].set_title('People with sepsis relative to active infections')
            axes2[2].set_xlabel('Time (Years)')
            axes2[2].set_ylabel('People with sepsis / infected people')
            axes2[2].set_ylim(bottom=0)
            axes2[2].grid(True, alpha=0.3)
        else:
            axes2[2].text(0.5, 0.5, 'Data not available', ha='center', va='center')
            axes2[2].set_title('People with sepsis relative to active infections')
            axes2[2].set_axis_off()
            
        # 4. Deaths in the Past Year (Rolling 365 Days)
        required_cols = [
            'deaths_past_year',
            'deaths_background_past_year',
            'deaths_sepsis_past_year',
            'deaths_infection_non_sepsis_past_year',
            'deaths_drug_toxicity_past_year',
        ]
        if all(col in df.columns for col in required_cols):
            plotted_any = False
            death_cause_styles = [
                ('deaths_past_year_proportion', 'black', 'All-cause'),
                ('deaths_background_past_year_proportion', 'gray', 'Background'),
                ('deaths_sepsis_past_year_proportion', 'red', 'Sepsis'),
                ('deaths_infection_non_sepsis_past_year_proportion', '#ff1493', 'Infection (non-sepsis)'),
                ('deaths_drug_toxicity_past_year_proportion', 'orange', 'Drug Toxicity'),
            ]
            for value_col, color, label in death_cause_styles:
                plotted_any |= plot_segmented_series(
                    axes2[3],
                    value_col,
                    color=color,
                    label=label,
                    min_year=1.0,
                    separate_policy_labels=False,
                )

            if plotted_any:
                axes2[3].set_title('Deaths in the Past Year (as Proportion of Current Population)')
                axes2[3].set_xlabel('Time (Years)')
                axes2[3].set_ylabel('Deaths in past year / current population')
                axes2[3].set_xlim(left=0)
                axes2[3].set_ylim(bottom=0)
                cause_handles = [
                    Line2D([0], [0], color=color, linewidth=2, linestyle='-', label=label)
                    for _, color, label in death_cause_styles
                ]
                cause_legend = axes2[3].legend(
                    handles=cause_handles,
                    title='Cause of Death',
                    loc='upper left',
                )
                axes2[3].add_artist(cause_legend)

                if 'policy_option' in df.columns:
                    available_policies = [
                        policy_value
                        for policy_value in POLICIES_TO_PLOT
                        if policy_value in df['policy_option'].dropna().unique().tolist()
                    ]
                else:
                    available_policies = [None]

                policy_handles = [
                    Line2D(
                        [0],
                        [0],
                        color='black',
                        linewidth=2,
                        linestyle=_policy_linestyle(policy_value),
                        label=_policy_label(policy_value),
                    )
                    for policy_value in available_policies
                ]
                if policy_handles:
                    axes2[3].legend(
                        handles=policy_handles,
                        title='Policy',
                        loc='upper right',
                    )
                axes2[3].grid(True, alpha=0.3)
            else:
                axes2[3].text(0.5, 0.5, 'No valid data to plot', ha='center', va='center')
                axes2[3].set_title('Deaths in the Past Year (as Proportion of Current Population)')
                axes2[3].set_axis_off()
        else:
            axes2[3].text(0.5, 0.5, 'Data not available', ha='center', va='center')
            axes2[3].set_title('Deaths in the Past Year (Rolling 365 Days)')
            axes2[3].set_axis_off()
            
        plt.tight_layout(rect=[0, 0, 1, 0.96])
        figure_path = _grouped_figure_path(2, config, run_identifier)
        savefig(figure_path, dpi=PLOT_DPI, bbox_inches=PLOT_BBOX)
        plt.close('all')
        del fig2, axes2
        gc.collect()
        print(f"[OK] Grouped figure 2 saved as '{figure_path.name}'")

    # --- Figure 3: Duration-Based Infection Proportions ---
    if config.create_grouped_figure_3:
        fig3, axes3 = plt.subplots(2, 2, figsize=(FIG_W, FIG_H))
        axes3 = axes3.flatten()
        fig3.suptitle('Grouped Figure 3: Duration-Based Infection Proportions', fontsize=16)
        
        # 1. Duration-Based Infection Proportions
        if 'infected_10_days_proportion' in df.columns and 'infected_21_days_proportion' in df.columns:
            plotted_10 = plot_segmented_series(
                axes3[0],
                'infected_10_days_proportion',
                color='green',
                label='Infected >10 Days',
            )
            plotted_30 = plot_segmented_series(
                axes3[0],
                'infected_21_days_proportion',
                color='brown',
                label='Infected >21 Days',
            )
            if plotted_10 or plotted_30:
                axes3[0].set_xlabel('Time (Years)')
                axes3[0].set_ylabel('Proportion of Currently Infected')
                axes3[0].set_title('Duration-Based Infection Proportions\n(Denominator: Currently Infected, excl. H. pylori)')
                axes3[0].set_ylim(bottom=0)
                axes3[0].legend()
                axes3[0].grid(True, alpha=0.3)
            else:
                axes3[0].text(0.5, 0.5, 'Data not available', ha='center', va='center')
                axes3[0].set_axis_off()
        else:
            axes3[0].text(0.5, 0.5, 'Data not available', ha='center', va='center')
            axes3[0].set_axis_off()
            
        # 2. Proportion of currently infected who are on drug
        if 'infected_and_on_drug_proportion' in df.columns:
            if plot_segmented_series(
                axes3[1],
                'infected_and_on_drug_proportion',
                color='blue',
                label='Infected & On Drug',
            ):
                axes3[1].set_xlabel('Time (Years)')
                axes3[1].set_ylabel('Proportion of Currently Infected')
                axes3[1].set_title('Proportion of Currently Infected Who Are On Drug (excl. H. pylori)')
                axes3[1].set_ylim(0, 1)
                axes3[1].legend()
                axes3[1].grid(True, alpha=0.3)
            else:
                axes3[1].text(0.5, 0.5, 'Data not available', ha='center', va='center')
                axes3[1].set_axis_off()
        else:
            axes3[1].text(0.5, 0.5, 'Data not available', ha='center', va='center')
            axes3[1].set_axis_off()
            
        # 3. Proportion of living people in each age group
        age_group_cols = [
            ('prop_age_0_5', '0-5'),
            ('prop_age_6_14', '6-14'),
            ('prop_age_15_49', '15-49'),
            ('prop_age_50_79', '50-79'),
            ('prop_age_80plus', '80+')
        ]
        if all(col in df.columns for col, _ in age_group_cols):
            plotted_any = False
            age_colors = ['#4daf4a', '#377eb8', '#ff7f00', '#984ea3', '#e41a1c']
            for (col, label), color in zip(age_group_cols, age_colors):
                plotted_any |= plot_segmented_series(
                    axes3[2],
                    col,
                    color=color,
                    label=label,
                )
        else:
            plotted_any = False

        if plotted_any:
            axes3[2].set_xlabel('Time (Years)')
            axes3[2].set_ylabel('Proportion of Living Population')
            axes3[2].set_title('Proportion of Living Population in Each Age Group')
            axes3[2].set_ylim(0, 1)
            axes3[2].legend()
            axes3[2].grid(True, alpha=0.3)
        else:
            axes3[2].text(0.5, 0.5, 'No data', ha='center', va='center', fontsize=14, color='gray')
            axes3[2].set_axis_off()
            
        # Each acquisition has exactly one carriage status at the event.
        # Missing halves of the pair cannot be treated as measured zeros.
        carrier = '_infection_acquisition_events_carrier_at_acquisition'
        other = '_infection_acquisition_events_non_carrier_at_acquisition'
        if not any(col.endswith((carrier, other)) for col in df.columns):
            carrier, other = '_newly_infected_carrier', '_newly_infected_non_carrier'
        bacteria_infection_cols = {
            col.removesuffix(carrier): (col, col.removesuffix(carrier) + other)
            for col in df.columns
            if col.endswith(carrier) and col.removesuffix(carrier) + other in df
        }

        if bacteria_infection_cols and 'total_population' in df.columns:
            bacteria_totals = [
                (name, (df[a] + df[b]).sum())
                for name, (a, b) in bacteria_infection_cols.items()
            ]
            # Sort by total cases (highest first)
            bacteria_totals.sort(key=lambda x: x[1], reverse=True)
            
            # Generate enough colors for all bacteria
            n_bacteria = len(bacteria_totals)
            colors = cm.tab20(np.linspace(0, 1, min(20, n_bacteria)))
            if n_bacteria > 20:
                extra_colors = cm.tab20b(np.linspace(0, 1, min(20, n_bacteria-20)))
                colors = np.vstack([colors, extra_colors])
            if n_bacteria > 40:
                extra_colors2 = cm.tab20c(np.linspace(0, 1, n_bacteria-40))
                colors = np.vstack([colors, extra_colors2])
            
            # Plot separate line for each bacteria
            for i, (bacteria_name, total_infections) in enumerate(bacteria_totals):
                a, b = bacteria_infection_cols[bacteria_name]
                incidence_rate = safe_divide(df[a] + df[b], df['total_population'])

                # Clean bacteria name for legend
                clean_name = bacteria_name.replace('_', ' ').title()
                plot_segmented_series(
                    axes3[3],
                    series=pd.Series(incidence_rate, index=df.index),
                    color=colors[i % len(colors)],
                    label=f"{clean_name} ({int(total_infections)})",
                    separate_policy_labels=False,
                )
            
            axes3[3].set_title('Daily infection acquisitions by bacterium')
            axes3[3].set_xlabel('Time (Years)')
            axes3[3].set_ylabel('Daily infection incidence (per person-day)')
            axes3[3].set_ylim(bottom=0)
            axes3[3].ticklabel_format(style='scientific', axis='y', scilimits=(-4, -4))
            # Move legend to the right but use 2 columns to prevent it from being too tall/overlapping
            axes3[3].legend(bbox_to_anchor=(1.05, 1), loc='upper left', fontsize=5, 
                           ncol=2, framealpha=0.9)
            axes3[3].grid(True, alpha=0.3)
            
            total_new_infections = sum(t[1] for t in bacteria_totals)
            print(f"Total new infections across all bacteria: {total_new_infections}")
        else:
            axes3[3].text(0.5, 0.5, 'Infection incidence data not available', ha='center', va='center', fontsize=12, color='gray')
            axes3[3].set_axis_off()
            
        plt.tight_layout(rect=[0, 0, 1, 0.96])
        # Increased hspace to 0.9 to prevent Y-axis overlap and shift bottom plots down
        plt.subplots_adjust(hspace=0.9, wspace=0.35)
        figure_path = _grouped_figure_path(3, config, run_identifier)
        savefig(figure_path, dpi=PLOT_DPI, bbox_inches=PLOT_BBOX)
        plt.close('all')
        del fig3, axes3
        gc.collect()
        print(f"[OK] Grouped figure 3 saved as '{figure_path.name}'")

    # --- Figure 4: Resistance and Testing Metrics ---
    if config.create_grouped_figure_4:
        fig4, axes4 = plt.subplots(1, 3, figsize=(FIG_W, FIG_H * 0.6))
        axes4 = axes4.flatten()
        fig4.suptitle('Grouped Figure 4: Resistance and Testing Metrics', fontsize=16)
        
        acquired = 'infection_acquisition_people_count'
        resistant = 'infection_acquisition_people_with_any_r_count'
        if acquired not in df and resistant not in df:
            acquired, resistant = 'newly_infected_count', 'newly_infected_with_resistance_count'
        if acquired in df and resistant in df:
            resistant_share = safe_divide(df[resistant], df[acquired])
            if plot_segmented_series(
                axes4[0],
                series=pd.Series(resistant_share, index=df.index),
                color='red',
                label='Resistance on Acquisition',
            ):
                axes4[0].set_title('Share of people acquiring infection\nwith any resistance at acquisition')
                axes4[0].set_ylabel('Proportion')
                axes4[0].set_ylim(0, 1)
                axes4[0].grid(True, alpha=0.3)
                axes4[0].legend()
            else:
                axes4[0].text(0.5, 0.5, 'Data not available', ha='center', va='center')
                axes4[0].set_axis_off()
        else:
            axes4[0].text(0.5, 0.5, 'Acquisition resistance unavailable',
                        ha='center', va='center', fontsize=12, color='gray')
            axes4[0].set_axis_off()
        
        # A person can have multiple infected organisms. The active records
        # counted in these two panels need not be unique people.
        test_identified_cols = [col for col in df.columns if col.endswith('_infected_with_test_identified') 
                               and not col.startswith('helicobacter_pylori_')]  # Exclude H. pylori to match denominator
        if test_identified_cols and 'total_currently_infected' in df.columns:
            total_test_identified = sum(df[col] for col in test_identified_cols)
            test_identified_prop = safe_divide(total_test_identified, df['total_currently_infected'])

            if plot_segmented_series(
                axes4[1],
                series=pd.Series(test_identified_prop, index=df.index),
                color='blue',
                label='Test Identified',
            ):
                axes4[1].set_title('Active infections with identification\n(excl. H. pylori)')
                axes4[1].set_ylabel('Records per infected person')
                axes4[1].set_ylim(bottom=0)
                axes4[1].grid(True, alpha=0.3)
                axes4[1].legend()
            else:
                axes4[1].text(0.5, 0.5, 'Data not available', ha='center', va='center')
                axes4[1].set_axis_off()
        else:
            axes4[1].text(0.5, 0.5, 'Data not available\n(test_identified columns)', 
                        ha='center', va='center', fontsize=12, color='gray')
            axes4[1].set_axis_off()
        
        # Resistance test results among active infections.
        test_resistance_cols = [col for col in df.columns if col.endswith('_infected_with_test_for_resistance')
                               and not col.startswith('helicobacter_pylori_')]  # Exclude H. pylori to match denominator
        if test_resistance_cols and 'total_currently_infected' in df.columns:
            total_test_resistance = sum(df[col] for col in test_resistance_cols)
            test_resistance_prop = safe_divide(total_test_resistance, df['total_currently_infected'])

            if plot_segmented_series(
                axes4[2],
                series=pd.Series(test_resistance_prop, index=df.index),
                color='green',
                label='Test for Resistance',
            ):
                axes4[2].set_title('Active infections with resistance results\n(excl. H. pylori)')
                axes4[2].set_xlabel('Time (Years)')
                axes4[2].set_ylabel('Records per infected person')
                axes4[2].set_ylim(bottom=0)
                axes4[2].grid(True, alpha=0.3)
                axes4[2].legend()
            else:
                axes4[2].text(0.5, 0.5, 'Data not available', ha='center', va='center')
                axes4[2].set_axis_off()
        else:
            axes4[2].text(0.5, 0.5, 'Data not available\n(test_for_resistance columns)', 
                        ha='center', va='center', fontsize=12, color='gray')
            axes4[2].set_axis_off()
        
        plt.tight_layout(rect=[0, 0, 1, 0.96])
        plt.subplots_adjust(wspace=0.4)
        figure_path = _grouped_figure_path(4, config, run_identifier)
        savefig(figure_path, dpi=PLOT_DPI, bbox_inches=PLOT_BBOX)
        plt.close('all')
        del fig4, axes4
        gc.collect()
        print(f"[OK] Grouped figure 4 saved as '{figure_path.name}'")

    # --- Grouped Figure 5: Infection Resolution Outcomes ---
    if config.create_grouped_figure_5:
        fig5, axes5 = plt.subplots(2, 2, figsize=(FIG_W, FIG_H))
        axes5 = axes5.flatten()
        fig5.suptitle('Grouped Figure 5: Infection Resolution Outcomes', fontsize=16)
        
        # Check for resolution data columns
        resolution_type_config = {
            'immune_clearance': {
                'label': 'Clearance (no drug)',
                'color': '#2ca02c',
            },
            'drug_assisted_clearance': {
                'label': 'Drug-Assisted Clearance',
                'color': '#1f77b4',
            },
            'death_from_sepsis': {
                'label': 'Death from Sepsis',
                'color': '#d62728',
            },
            'death_from_background': {
                'label': 'Death from Background Causes',
                'color': '#ff7f0e',
            },
            'death_from_infection_non_sepsis': {
                'label': 'Death from Infection (non-sepsis)',
                'color': '#ff1493',
            },
            'death_from_toxicity': {
                'label': 'Death from Drug Toxicity',
                'color': '#8c564b',
            },
        }
        resolution_types = list(resolution_type_config.keys())
        resolution_cols = [col for col in df.columns if any(col.endswith(f'_{res_type}') for res_type in resolution_types)]
        
        if resolution_cols:
            # Group resolution columns by type
            resolution_data = {}
            for res_type in resolution_types:
                type_cols = [col for col in df.columns if col.endswith(f'_{res_type}')]
                if type_cols:
                    resolution_data[res_type] = df[type_cols].sum(axis=1, min_count=1)
                else:
                    resolution_data[res_type] = pd.Series(np.nan, index=df.index)

            resolution_df = pd.DataFrame(resolution_data)
            total_resolutions = resolution_df.sum(axis=1, min_count=1)
            
            # Calculate percentages (avoid division by zero)
            percentages = {}
            for res_type in resolution_types:
                percentages[res_type] = safe_divide(
                    resolution_df[res_type],
                    total_resolutions,
                    default=0,
                ) * 100
            
            # Find timesteps where we have any resolutions
            has_resolutions = total_resolutions > 0
            
            # 1. Percentage distribution of resolution types (top-left)
            # Legend metadata keyed by resolution type for consistent labels/colors
            labels = {key: value['label'] for key, value in resolution_type_config.items()}
            colors = {key: value['color'] for key, value in resolution_type_config.items()}

            # Only plot timesteps where we have resolutions
            time_with_resolutions = df['time_in_years'][has_resolutions]
            
            # Prepare data for stackplot
            stack_data = []
            stack_labels = []
            stack_colors = []
            
            for res_type in resolution_types:
                data_for_stack = percentages[res_type][has_resolutions]
                if np.any(data_for_stack > 0):  # Only include if this type actually occurs
                    stack_data.append(data_for_stack)
                    stack_labels.append(labels[res_type])
                    stack_colors.append(colors[res_type])
            
            if stack_data:
                axes5[0].stackplot(time_with_resolutions, *stack_data, 
                                 labels=stack_labels, colors=stack_colors, alpha=0.8)
                axes5[0].set_title('Infection Resolution Outcomes\n(Percentage Distribution)')
                axes5[0].set_ylabel('Percentage of Resolutions (%)')
                axes5[0].set_ylim(0, 100)
                axes5[0].legend(loc='upper right', fontsize=8)
                axes5[0].grid(True, alpha=0.3)
        
            # 2. Absolute counts over time (top-right)
            axes5_count_plotted = False
            for res_type in resolution_types:
                series = resolution_df[res_type]
                if series.notna().any():
                    smoothed = (
                        series
                        .rolling(window=SMOOTHING_WINDOW_DAYS, min_periods=1, center=True)
                        .mean()
                    )
                    plotted = plot_segmented_series(
                        axes5[1],
                        series=smoothed,
                        color=colors[res_type],
                        label=labels[res_type],
                        already_smoothed=True,
                        separate_policy_labels=False,
                    )
                    axes5_count_plotted = axes5_count_plotted or plotted

            if axes5_count_plotted:
                axes5[1].set_title('Infection Resolution Counts Over Time\n(All Bacteria Combined)')
                axes5[1].set_ylabel('Resolution Events per Day')
                axes5[1].set_ylim(bottom=0)
                # Add policy line style key manually
                custom_lines = [
                    Line2D([0], [0], color='gray', lw=2, linestyle='-'),
                    Line2D([0], [0], color='gray', lw=2, linestyle=':'),
                    Line2D([0], [0], color='gray', lw=2, linestyle='--'),
                ]
                # distinct colors legend
                first_legend = axes5[1].legend(loc='upper left', fontsize=8)
                axes5[1].add_artist(first_legend)
                
                # Add a second legend for policies
                axes5[1].legend(
                    custom_lines, ['Policy 0', 'Policy 1', 'Policy 2'],
                    loc='center left', bbox_to_anchor=(1, 0.5), fontsize=8, title='Policies'
                )
                
                axes5[1].grid(True, alpha=0.3)
            else:
                axes5[1].text(0.5, 0.5, 'No resolution count data', ha='center', va='center', fontsize=12, color='gray')
                axes5[1].set_axis_off()
            
            # 4. Resolution rate as proportion of total infections (bottom-right)
            if 'total_currently_infected' in df.columns:
                total_daily_resolutions = total_resolutions
                smoothed_resolutions = pd.Series(total_daily_resolutions).rolling(window=SMOOTHING_WINDOW_DAYS, min_periods=1, center=True).mean()
                smoothed_infections = pd.Series(df['total_currently_infected']).rolling(window=SMOOTHING_WINDOW_DAYS, min_periods=1, center=True).mean()
                
                # Calculate resolution rate as percentage of current infections
                resolution_rate = np.where(smoothed_infections > 0, 
                                         (smoothed_resolutions / smoothed_infections) * 100, 0)
                
                plotted_rate = plot_segmented_series(
                    axes5[3],
                    series=pd.Series(resolution_rate, index=df.index),
                    color='black',
                    label='Daily Resolution Rate',
                    already_smoothed=True,
                )
                if plotted_rate:
                    axes5[3].set_title('Daily Resolution Rate\n(% of Currently Infected, excl. H. pylori)')
                    axes5[3].set_xlabel('Time (Years)')
                    axes5[3].set_ylabel('Daily Resolutions / Current Infections (%)')
                    axes5[3].set_ylim(bottom=0)
                    axes5[3].grid(True, alpha=0.3)
                    axes5[3].legend()
                else:
                    axes5[3].text(0.5, 0.5, 'No resolution rate data', ha='center', va='center', fontsize=12, color='gray')
                    axes5[3].set_axis_off()
            else:
                axes5[3].text(0.5, 0.5, 'Total infection data not available', 
                            ha='center', va='center', fontsize=12, color='gray')
                axes5[3].set_axis_off()
        
        else:
            # Only these panels depend on the resolution columns.
            for i in (0, 1, 3):
                axes5[i].text(0.5, 0.5, 'No infection resolution data found', 
                            ha='center', va='center', fontsize=12, color='gray')
                axes5[i].set_axis_off()
        
        # These two observed series are independent of the resolution fields.
        # 3. Total Currently Infected vs Total On Drug (bottom-left)
        if 'total_currently_infected' in df.columns and 'currently_taking_drug_count' in df.columns:
            # Apply smoothing to both series
            infected_smooth = pd.Series(df['total_currently_infected']).rolling(
                window=SMOOTHING_WINDOW_DAYS, min_periods=1, center=True
            ).mean()
            on_drug_smooth = pd.Series(df['currently_taking_drug_count']).rolling(
                window=SMOOTHING_WINDOW_DAYS, min_periods=1, center=True
            ).mean()

            infected_plotted = plot_segmented_series(
                axes5[2],
                series=infected_smooth,
                color='red',
                label='Currently Infected (excl. H. pylori)',
                already_smoothed=True,
            )
            on_drug_plotted = plot_segmented_series(
                axes5[2],
                series=on_drug_smooth,
                color='blue',
                label='Currently On Drug',
                already_smoothed=True,
            )

            if infected_plotted or on_drug_plotted:
                axes5[2].set_title('Total Currently Infected vs Total On Drug (excl. H. pylori)')
                axes5[2].set_xlabel('Time (Years)')
                axes5[2].set_ylabel('Number of People')
                axes5[2].set_ylim(bottom=0)
                axes5[2].legend(fontsize=8)
                axes5[2].grid(True, alpha=0.3)
            else:
                axes5[2].text(0.5, 0.5, 'No infection or drug data to plot', ha='center', va='center', fontsize=12, color='gray')
                axes5[2].set_axis_off()

        else:
            axes5[2].text(0.5, 0.5, 'Data not available\n(total_currently_infected or currently_taking_drug_count)',
                        ha='center', va='center', fontsize=12, color='gray')
            axes5[2].set_title('Total Currently Infected vs Total On Drug (excl. H. pylori)')
            axes5[2].set_axis_off()

        plt.tight_layout(rect=[0, 0, 1, 0.96])
        figure_path = _grouped_figure_path(5, config, run_identifier)
        savefig(figure_path, dpi=PLOT_DPI, bbox_inches=PLOT_BBOX)
        plt.close('all')
        del fig5, axes5
        gc.collect()
        print(f"[OK] Grouped figure 5 saved as '{figure_path.name}'")

    if config.create_grouped_figure_6:
        fig6, axes6 = plt.subplots(2, 2, figsize=(FIG_W, FIG_H))
        axes6 = axes6.flatten()
        fig6.suptitle('Figure 6: Antibiotic activity (excluding H. pylori)', fontsize=16)

        # The two sums describe the same set of exposures. A patient count
        # is not a denominator for the fraction of potential activity retained.
        pairs = activity_pairs(df.columns)
        pairs.pop('helicobacter_pylori', None)
        # CSV and Parquet can give these columns different physical dtypes.
        # Accumulate both totals in float64 so cache hits reproduce a fresh plot.
        def activity_total(columns):
            return df[columns].astype("float64").sum(axis=1, min_count=1)

        applied = activity_total([a for a, _ in pairs.values()])
        possible = activity_total([b for _, b in pairs.values()])
        retained = safe_divide(applied, possible.where(possible >= 1e-9))
        for panel, values, title, ylabel, color in (
            (0, retained, 'Fraction of potential activity retained', 'Fraction', 'navy'),
            (1, applied, 'Total antibiotic activity', 'Activity sum', 'red'),
            (2, possible, 'Maximum possible activity', 'Activity sum', 'green'),
        ):
            ax = axes6[panel]
            if plot_segmented_series(ax, series=values, color=color, label=title):
                ax.set_title(title)
                ax.set_ylabel(ylabel)
                ax.set_ylim(bottom=0, top=1 if panel == 0 else None)
                ax.grid(True, alpha=0.3)
                ax.legend()
            else:
                ax.text(0.5, 0.5, 'Activity data unavailable', ha='center', va='center')
                ax.set_axis_off()

        # Rank by treated infection burden over the latest 5,000 observations.
        burden = {}
        for bacterium, (_, maximum) in pairs.items():
            treated = f'{bacterium}_infected_and_on_any_drug'
            if treated in df and (df[maximum] >= 1e-9).any():
                burden[bacterium] = df[treated].tail(5000).mean()
        top = sorted(burden, key=burden.get, reverse=True)[:8]
        for bacterium, color in zip(top, plt.cm.tab10.colors):
            actual, maximum = pairs[bacterium]
            ratio = safe_divide(df[actual], df[maximum].where(df[maximum] >= 1e-9))
            plot_segmented_series(
                axes6[3], series=ratio, color=color,
                label=bacterium.replace('_', ' ').title(),
            )
        if axes6[3].lines:
            axes6[3].set_title('Activity retained by bacterium\n(up to eight by treated infection burden)')
            axes6[3].set_xlabel('Time (Years)')
            axes6[3].set_ylabel('Fraction')
            axes6[3].set_ylim(0, 1)
            axes6[3].grid(True, alpha=0.3)
            axes6[3].legend(fontsize=7, loc='upper left')
        else:
            axes6[3].text(0.5, 0.5, 'No per-bacterium activity data', ha='center', va='center')
            axes6[3].set_axis_off()

        plt.tight_layout(rect=[0, 0, 1, 0.96])
        figure_path = _grouped_figure_path(6, config, run_identifier)
        savefig(figure_path, dpi=PLOT_DPI, bbox_inches=PLOT_BBOX)
        plt.close(fig6)
        print(f"[OK] Grouped figure 6 saved as '{figure_path.name}'")

    if config.create_grouped_figure_7:
        fig7, axes7 = plt.subplots(2, 2, figsize=(FIG_W, FIG_H))
        axes7 = axes7.flatten()
        fig7.suptitle('Figure 7: Proportion of Infections with Drug Started by Day 7', fontsize=16, fontweight='bold')
        
        # Find day-7 evaluation and drug use columns
        day_7_eval_cols = [col for col in df.columns if col.endswith('_day_7_evaluations')]
        day_7_used_cols = [col for col in df.columns if col.endswith('_day_7_drug_used')]
        
        if day_7_eval_cols and day_7_used_cols:
            # Create bacteria names from column names
            bacteria_names = []
            for col in day_7_eval_cols:
                bacteria_name = col.replace('_day_7_evaluations', '').replace('_', ' ').title()
                bacteria_names.append(bacteria_name)
            
            print(f"Processing day-7 data for {len(bacteria_names)} bacteria types")
            
            # 1. Overall Proportion of Infections with Drug Started by Day 7 (top-left)
            # Calculate overall proportion across all bacteria
            total_evaluations = sum_rows(day_7_eval_cols)
            total_drug_used = sum_rows(day_7_used_cols)
            
            # Calculate proportion (avoid division by zero)
            overall_proportions = total_drug_used / total_evaluations.replace(0, np.nan)

            if plot_segmented_series(
                axes7[0],
                series=pd.Series(overall_proportions, index=df.index),
                color='darkblue',
                label='Overall Proportion',
            ):
                axes7[0].set_title('Proportion of Infections with Drug Started by Day 7\n(All Bacteria Combined)')
                axes7[0].set_ylabel('Proportion')
                axes7[0].set_ylim(0, 1)
                axes7[0].grid(True, alpha=0.3)
                axes7[0].legend()
            else:
                axes7[0].text(0.5, 0.5, 'No day-7 proportion data', ha='center', va='center')
                axes7[0].set_axis_off()
            
            # Removed the inset summary box to keep the plot uncluttered
            
            # 2. Number of Day 7 Evaluations Over Time (top-right)
            if plot_segmented_series(
                axes7[1],
                series=total_evaluations,
                color='green',
                label='Day 7 Evaluations',
            ):
                axes7[1].set_title('Number of Day 7 Evaluations Over Time\n(Count of infections reaching 7 days)')
                axes7[1].set_ylabel('Count')
                axes7[1].set_ylim(bottom=0)
                axes7[1].grid(True, alpha=0.3)
                axes7[1].legend()
            else:
                axes7[1].text(0.5, 0.5, 'No evaluation counts available', ha='center', va='center')
                axes7[1].set_axis_off()
            
            # 3. Proportion by ALL Bacteria (bottom-left)
            # Calculate overall proportions by bacteria
            bacteria_proportions = {}
            for i, bacteria_name in enumerate(bacteria_names):
                eval_col = day_7_eval_cols[i]
                used_col = day_7_used_cols[i]
                
                total_evals = df[eval_col].sum()
                total_used = df[used_col].sum()
                
                if total_evals > 0:
                    bacteria_proportions[bacteria_name] = total_used / total_evals
                else:
                    bacteria_proportions[bacteria_name] = 0
            
            # Include ALL bacteria (not just top 8)
            sorted_bacteria = sorted(bacteria_proportions.items(), key=lambda x: x[1], reverse=True)
            
            if sorted_bacteria:
                # Use high-contrast, distinguishable colors for better visual separation
                num_bacteria = len(sorted_bacteria)
                if num_bacteria <= 10:
                    bacteria_colors = plt.cm.Set3(np.linspace(0, 1, num_bacteria))  # More distinct than tab10
                elif num_bacteria <= 20:
                    bacteria_colors = plt.cm.tab20(np.linspace(0, 1, num_bacteria))
                else:
                    # For many bacteria, use a combination of high-contrast qualitative colormaps
                    colors1 = plt.cm.Set1(np.linspace(0, 1, min(9, num_bacteria)))
                    colors2 = plt.cm.Set2(np.linspace(0, 1, min(8, max(0, num_bacteria-9))))
                    colors3 = plt.cm.Dark2(np.linspace(0, 1, min(8, max(0, num_bacteria-17))))
                    colors4 = plt.cm.Accent(np.linspace(0, 1, max(0, num_bacteria-25)))
                    bacteria_colors = np.vstack([colors1, colors2, colors3, colors4])[:num_bacteria]
                
                legend_handles = []
                legend_labels = []
                
                for i, (bacteria_name, _) in enumerate(sorted_bacteria):
                    # Find the corresponding column indices
                    bacteria_idx = bacteria_names.index(bacteria_name)
                    eval_col = day_7_eval_cols[bacteria_idx]
                    used_col = day_7_used_cols[bacteria_idx]
                    
                    # Calculate time series proportions for this bacteria
                    bacteria_evals = df[eval_col]
                    bacteria_used = df[used_col]
                    bacteria_props = bacteria_used / bacteria_evals.replace(0, np.nan)
                    
                    plot_segmented_series(
                        axes7[2],
                        series=pd.Series(bacteria_props, index=df.index),
                        color=bacteria_colors[i],
                        label=bacteria_name[:20],
                        separate_policy_labels=False,
                    )

                    # Store for legend (policy line styles explained separately)
                    legend_handles.append(
                        Line2D([], [], color=bacteria_colors[i], linewidth=1.2)
                    )
                    legend_labels.append(bacteria_name[:20])
                
                axes7[2].set_title('Day 7 Drug Initiation by Bacteria\n(All Bacteria)')
                axes7[2].set_xlabel('Time (Years)')
                axes7[2].set_ylabel('Proportion')
                axes7[2].set_ylim(0, 1)
                axes7[2].grid(True, alpha=0.3)
                # No legend on the plot itself - will be in bottom-right panel
            else:
                axes7[2].text(0.5, 0.5, 'No bacteria data available', 
                            ha='center', va='center', fontsize=12, color='gray')
                axes7[2].set_axis_off()
                legend_handles = []
                legend_labels = []
            
            # 4. Legend Panel (bottom-right)
            # Create legend for the bacteria lines from bottom-left plot
            if 'legend_handles' in locals() and 'legend_labels' in locals() and legend_handles:
                axes7[3].axis('off')  # Turn off axis for clean legend display
                
                # Create the legend with multiple columns to fit more bacteria - no frame
                num_cols = min(3, max(1, len(legend_labels) // 12))  # 3 columns max, adjust based on count
                legend = axes7[3].legend(legend_handles, legend_labels, 
                                       loc='center', fontsize=8, 
                                       ncol=num_cols, 
                                       title='Bacteria Legend',
                                       title_fontsize=10,
                                       frameon=False)  # Remove frame background
            else:
                axes7[3].text(0.5, 0.5, 'No legend data available', 
                            ha='center', va='center', fontsize=12, color='gray')
                axes7[3].set_axis_off()
        
        else:
            # No day-7 data found
            for i in range(4):
                axes7[i].text(0.5, 0.5, 'Day 7 treatment data unavailable',
                            ha='center', va='center', fontsize=12, color='gray')
                axes7[i].set_axis_off()
        
        plt.tight_layout(rect=[0, 0, 1, 0.96])
        figure_path = _grouped_figure_path(7, config, run_identifier)
        savefig(figure_path, dpi=PLOT_DPI, bbox_inches=PLOT_BBOX)
        plt.close('all')
        del fig7, axes7
        gc.collect()
        print(f"[OK] Grouped figure 7 saved as '{figure_path.name}'")

    # --- Grouped Figure 8: Infectious Syndrome Tracking ---
    if config.create_grouped_figure_8:
        fig8, axes8 = plt.subplots(2, 2, figsize=(FIG_W, FIG_H))
        axes8 = axes8.flatten()
        fig8.suptitle('Figure 8: Population Dynamics and Infection Patterns Over Time', fontsize=16, fontweight='bold')
        
        # Find syndrome columns
        syndrome_cols = [col for col in df.columns if col.startswith('syndrome_') and col.endswith('_infected')]
        
        if syndrome_cols:
            print(f"Processing syndrome data for {len(syndrome_cols)} syndromes")
            
            # Define time mask and subset for consistent plotting
            mask = df['time_in_years'] >= 1.0
            time_subset = df['time_in_years'][mask]
            
            # 1. Stacked Bar Chart of Syndrome Proportions Over Time (top-left)
            syndrome_data = df[syndrome_cols].values
            total_infected = syndrome_data.sum(axis=1)
            
            # Calculate proportions (avoid division by zero)
            syndrome_proportions = np.zeros_like(syndrome_data, dtype=float)
            nonzero_mask = total_infected > 0
            syndrome_proportions[nonzero_mask] = syndrome_data[nonzero_mask] / total_infected[nonzero_mask, np.newaxis]
            
            # Create time series with smoothing
            syndrome_props_smooth = np.zeros_like(syndrome_proportions)
            for i in range(len(syndrome_cols)):
                syndrome_props_smooth[:, i] = pd.Series(syndrome_proportions[:, i]).rolling(
                    window=min(SMOOTHING_WINDOW_DAYS, len(syndrome_proportions)),
                    min_periods=1, center=True
                ).mean()
            
            # Create stacked area plot
            syndrome_colors = plt.cm.tab10(np.linspace(0, 1, len(syndrome_cols)))
            
            # Use every 100th point to reduce density for better visualization
            step = max(1, len(df) // 500)  # Show ~500 points maximum
            time_subset_sampled = df['time_in_years'].iloc[::step]
            props_subset = syndrome_props_smooth[::step]
            
            bottom = np.zeros(len(time_subset_sampled))
            
            # Create meaningful syndrome labels based on medical definitions from config.rs
            syndrome_names = {
                1: 'uti_genitourinary',
                2: 'skin_soft_tissue', 
                3: 'respiratory',
                4: 'bloodstream_bacteremia',
                5: 'intra_abdominal',
                6: 'central_nervous_system',
                7: 'gastrointestinal',
                8: 'genital',
                9: 'bone_joint',
                10: 'other_syndrome'  # Not explicitly defined in config
            }
            
            syndrome_labels = []
            for i in range(len(syndrome_cols)):
                syndrome_num = i + 1
                syndrome_name = syndrome_names.get(syndrome_num, f'syndrome_{syndrome_num}')
                syndrome_labels.append(f'S{syndrome_num}: {syndrome_name}')
            
            for i, (color, label) in enumerate(zip(syndrome_colors, syndrome_labels)):
                axes8[0].fill_between(time_subset_sampled, bottom, bottom + props_subset[:, i], 
                                    color=color, alpha=0.7, label=label)
                bottom += props_subset[:, i]
            
            axes8[0].set_title('Infectious Syndrome Distribution Over Time\n(Stacked Proportions, 0-1 Scale)')
            axes8[0].set_xlabel('Time (Years)')
            axes8[0].set_ylabel('Proportion')
            axes8[0].set_ylim(0, 1)
            axes8[0].grid(True, alpha=0.3)
            axes8[0].legend(fontsize=8, loc='center left', bbox_to_anchor=(1, 0.5))
            
            # Removed the inset summary box to keep the plot uncluttered
            
            # Handle other panels with fallback for missing data
            # 2. Regional Population Distribution (top-right)
            region_prefixes = [
                'north_america',
                'south_america',
                'africa',
                'asia',
                'europe',
                'oceania',
                'home',
            ]
            region_cols = [
                f"{prefix}_population" for prefix in region_prefixes if f"{prefix}_population" in df.columns
            ]
            
            if region_cols:
                print(f"Processing region data for {len(region_cols)} regions")
                
                # Get region population data
                region_data = df[region_cols].values
                total_population = region_data.sum(axis=1)
                
                # Create time series with smoothing (absolute numbers, not proportions)
                region_data_smooth = np.zeros_like(region_data, dtype=float)
                for i in range(len(region_cols)):
                    region_data_smooth[:, i] = pd.Series(region_data[:, i]).rolling(
                        window=min(SMOOTHING_WINDOW_DAYS, len(region_data)),
                        min_periods=1, center=True
                    ).mean()
                
                # Create stacked area plot
                region_colors = plt.cm.Set3(np.linspace(0, 1, len(region_cols)))
                
                # Use every 100th point to reduce density for better visualization
                step = max(1, len(df) // 500)  # Show ~500 points maximum
                time_subset_region = df['time_in_years'].iloc[::step]
                data_subset = region_data_smooth[::step]
                
                bottom = np.zeros(len(time_subset_region))
                
                # Create region labels (clean up column names)
                region_labels = []
                for col in region_cols:
                    region_name = col.replace('_population', '').replace('_', ' ').title()
                    region_labels.append(region_name)
                
                for i, (color, label) in enumerate(zip(region_colors, region_labels)):
                    axes8[1].fill_between(time_subset_region, bottom, bottom + data_subset[:, i], 
                                        color=color, alpha=0.7, label=label)
                    bottom += data_subset[:, i]
                
                axes8[1].set_title('Regional Population Distribution Over Time\n(Absolute Numbers)')
                axes8[1].set_xlabel('Time (Years)')
                axes8[1].set_ylabel('Population Count')
                axes8[1].set_ylim(0, None)  # Auto-scale to maximum population
                axes8[1].grid(True, alpha=0.3)
                axes8[1].legend(fontsize=8, loc='center left', bbox_to_anchor=(1, 0.5))
                
                # Format y-axis with thousands separators
                axes8[1].ticklabel_format(style='plain', axis='y')
                axes8[1].yaxis.set_major_formatter(plt.FuncFormatter(lambda x, p: f'{int(x):,}'))
                
                # Removed the inset summary box to keep the plot uncluttered
            else:
                # No region data found
                axes8[1].text(0.5, 0.5, f'No region data found\nExpected columns: north_america_population, etc.\nFound columns: {len(region_cols)}', 
                            ha='center', va='center', fontsize=12, color='gray')
                axes8[1].set_axis_off()
            
            # Add panels 3-4 with meaningful data
            
            # Panel 3: Drug Failure Events by Top Bacteria
            drug_failure_cols = [col for col in df.columns if '_drug_failure_events_' in col and 'north_america' in col]
            if drug_failure_cols:
                # Extract bacteria names from drug failure columns
                bacteria_failure_data = {}
                for col in drug_failure_cols:
                    bacteria_name = col.split('_drug_failure_events_')[0]
                    bacteria_display = bacteria_name.replace('_', ' ').title()
                    
                    # Sum failure events across all regions for this bacteria
                    region_cols = [c for c in df.columns if c.startswith(f"{bacteria_name}_drug_failure_events_")]
                    if region_cols:
                        total_failures = sum_rows(region_cols)
                        bacteria_failure_data[bacteria_display] = total_failures
                
                if bacteria_failure_data:
                    # Select top 5 bacteria by total failure events
                    total_failures_by_bacteria = {name: data.sum() for name, data in bacteria_failure_data.items()}
                    top_bacteria = sorted(total_failures_by_bacteria.items(), key=lambda x: x[1], reverse=True)[:5]
                    
                    colors = plt.cm.Set3(np.linspace(0, 1, len(top_bacteria)))
                    plotted_any = False
                    for (bacteria_name, _), color in zip(top_bacteria, colors):
                        if bacteria_name in bacteria_failure_data:
                            plotted_any |= plot_segmented_series(
                                axes8[2],
                                series=pd.Series(bacteria_failure_data[bacteria_name], index=df.index),
                                color=color,
                                label=bacteria_name,
                            )
                    
                    if plotted_any:
                        axes8[2].set_title('Drug Failure Events Over Time\n(Top 5 Bacteria by Total Failures)')
                        axes8[2].set_xlabel('Time (Years)')
                        axes8[2].set_ylabel('Drug Failure Events')
                        axes8[2].set_ylim(bottom=0)
                        axes8[2].grid(True, alpha=0.3)
                        axes8[2].legend(fontsize=8, loc='center left', bbox_to_anchor=(1, 0.5))
                    else:
                        axes8[2].text(0.5, 0.5, 'No drug failure data\navailable', ha='center', va='center', fontsize=12, color='gray')
                        axes8[2].set_axis_off()
                else:
                    axes8[2].text(0.5, 0.5, 'No drug failure data\navailable', ha='center', va='center', fontsize=12, color='gray')
                    axes8[2].set_axis_off()
            else:
                axes8[2].text(0.5, 0.5, 'No drug failure data\navailable', ha='center', va='center', fontsize=12, color='gray')
                axes8[2].set_axis_off()
            
            # Panel 4: Infection Resolution Patterns (Deaths by Cause)
            death_cols = [
                'deaths_background',
                'deaths_sepsis',
                'deaths_infection_non_sepsis',
                'deaths_drug_toxicity',
            ]
            if all(col in df.columns for col in death_cols):
                death_data = df[death_cols]
                colors = ['lightgray', 'red', 'purple', 'orange']
                labels = [
                    'Background Deaths',
                    'Sepsis Deaths',
                    'Infection (non-sepsis) Deaths',
                    'Drug Toxicity Deaths',
                ]
                
                bottom = np.zeros(len(df['time_in_years'][mask]))
                for i, (col, color, label) in enumerate(zip(death_cols, colors, labels)):
                    smoothed_data = pd.Series(df[col]).rolling(window=SMOOTHING_WINDOW_DAYS, min_periods=1, center=True).mean()
                    axes8[3].fill_between(df['time_in_years'][mask], bottom, bottom + smoothed_data[mask], 
                                        color=color, alpha=0.7, label=label)
                    bottom += smoothed_data[mask]
                
                axes8[3].set_title('Number of Daily Deaths by Cause\n(Stacked Area Chart)')
                axes8[3].set_xlabel('Time (Years)')
                axes8[3].set_ylabel('Number of Deaths')
                axes8[3].set_ylim(bottom=0)
                axes8[3].grid(True, alpha=0.3)
                axes8[3].legend(fontsize=8, loc='center left', bbox_to_anchor=(1, 0.5))
                
                # Removed the previous summary textbox so the panel focuses purely on trend lines
            else:
                axes8[3].text(0.5, 0.5, 'No death cause data\navailable', ha='center', va='center', fontsize=12, color='gray')
                axes8[3].set_axis_off()
        
        else:
            # No syndrome data found
            for i in range(4):
                if i == 0:
                    axes8[i].text(0.5, 0.5, f'No syndrome data found\nExpected columns: syndrome_1_infected, ..., syndrome_10_infected\nFound columns: {len(syndrome_cols)}', 
                                ha='center', va='center', fontsize=12, color='gray')
                else:
                    axes8[i].text(0.5, 0.5, 'Syndrome data\nnot available', 
                                ha='center', va='center', fontsize=12, color='gray')
                axes8[i].set_axis_off()
        
        plt.tight_layout(rect=[0, 0, 1, 0.96])
        figure_path = _grouped_figure_path(8, config, run_identifier)
        savefig(figure_path, dpi=PLOT_DPI, bbox_inches=PLOT_BBOX)
        plt.close('all')
        del fig8, axes8
        gc.collect()
        print(f"[OK] Grouped figure 8 saved as '{figure_path.name}'")

    # --- Grouped Figure 9: Drug Initiation Patterns Over Time ---
    if config.create_grouped_figure_9:
        fig9, axes9 = plt.subplots(2, 2, figsize=(FIG_W, FIG_H))
        axes9 = axes9.flatten()
        fig9.suptitle('Figure 9: Drug Initiation Patterns Over Time', fontsize=16, fontweight='bold')
        
        # Check if new_drug_initiations_count columns exist
        if 'new_drug_initiations_count' in df.columns:
            print("Processing new drug initiations data")
            
            # 1. New Drug Initiations Over Time (top-left)
            plotted_any = plot_segmented_series(
                axes9[0],
                'new_drug_initiations_count',
                color='darkgreen',
                label='All New Drug Initiations',
            )
            
            infected_starts = 'new_drug_initiations_with_active_infection_count'
            if infected_starts not in df:
                infected_starts = 'new_drug_initiations_count_infected'
            if infected_starts in df:
                plotted_any |= plot_segmented_series(
                    axes9[0],
                    infected_starts,
                    color='red',
                    label='Starts with active infection',
                )
            
            if plotted_any:
                axes9[0].set_title('Daily New Drug Initiations Over Time')
                axes9[0].set_xlabel('Time (Years)')
                axes9[0].set_ylabel('People starting treatment')
                axes9[0].set_ylim(bottom=0)
                axes9[0].grid(True, alpha=0.3)
                axes9[0].legend()
            else:
                axes9[0].text(0.5, 0.5, 'New drug initiations data\nnot available', 
                             ha='center', va='center', fontsize=12, color='gray')
                axes9[0].set_axis_off()
            
            # Removed the inset summary box to keep the plot uncluttered
        else:
            axes9[0].text(0.5, 0.5, 'New drug initiations data\nnot available', 
                         ha='center', va='center', fontsize=12, color='gray')
            axes9[0].set_axis_off()
        
        # 2. Polypharmacy Distribution Over Time (top-right, panel 9b)
        polypharmacy_cols = ['currently_taking_drug_count', 'taking_two_drugs_count']
        if all(col in df.columns for col in polypharmacy_cols):
            # The historical one/two/three-plus cells are uncollected. The
            # observed second counter includes everyone taking at least two.
            users = df['currently_taking_drug_count']
            multiple = df['taking_two_drugs_count']
            counts = pd.DataFrame({'One antibiotic': users - multiple,
                                   'Two or more': multiple})
            smoothed = counts.rolling(SMOOTHING_WINDOW_DAYS, min_periods=1, center=True).mean()
            axes9[1].stackplot(df['time_in_years'], *smoothed.to_numpy().T,
                               labels=counts.columns, colors=['lightblue', 'orange'], alpha=0.8)
            axes9[1].set_title('Concurrent antibiotic use')
            axes9[1].set_xlabel('Time (Years)')
            axes9[1].set_ylabel('Number of People')
            axes9[1].set_ylim(bottom=0)
            axes9[1].grid(True, alpha=0.3)
            axes9[1].legend(loc='upper right')
            
            # Removed the inset summary box to keep the plot uncluttered
        else:
            axes9[1].text(0.5, 0.5, 'Polypharmacy data\nnot available', 
                         ha='center', va='center', fontsize=12, color='gray')
            axes9[1].set_axis_off()
        
        # 3. Treatment Failure Proportion Over Time (bottom-left, panel 9c)
        # The current native failure counter is an unmeasured placeholder.
        # Only earlier files with an actual measured series can fill panel 9c.
        failure_cols = ['infected_on_drug_with_previous_failure', 'currently_infected_and_on_drug_count']
        if all(col in df.columns for col in failure_cols):
            print("Processing treatment failure data")
            
            failure_percentage = 100 * safe_divide(
                df['infected_on_drug_with_previous_failure'],
                df['currently_infected_and_on_drug_count'],
            )

            if plot_segmented_series(
                axes9[2],
                series=pd.Series(failure_percentage, index=df.index),
                color='darkred',
                label='Previous Treatment Failure %',
            ):
                axes9[2].set_title('Proportion of Infected People on Drug\nwith Previous Treatment Failure')
                axes9[2].set_xlabel('Time (Years)')
                axes9[2].set_ylabel('Percentage (%)')
                axes9[2].set_ylim(bottom=0)
                axes9[2].grid(True, alpha=0.3)
                axes9[2].legend()
            else:
                axes9[2].text(0.5, 0.5, 'Treatment failure data\nnot available', 
                             ha='center', va='center', fontsize=12, color='gray')
                axes9[2].set_axis_off()
            
            # Removed the inset summary box to keep the plot uncluttered
        else:
            axes9[2].text(0.5, 0.5, 'Treatment failure data\nnot available', 
                         ha='center', va='center', fontsize=12, color='gray')
            axes9[2].set_axis_off()
        
        # 4. Sepsis Deaths in the Past Year
        if 'deaths_sepsis_past_year' in df.columns or 'deaths_sepsis_past_year_proportion' in df.columns:
            # Preprocessing derives the proportion from the past-year death series.
            prop_col = 'deaths_sepsis_past_year_proportion'
            if prop_col in df.columns:
                plotted_sepsis = plot_segmented_series(
                    axes9[3],
                    prop_col,
                    color={1: 'black', 2: 'green', None: 'red'},
                    label='Sepsis',
                    min_year=1.0,
                )
                
                if plotted_sepsis:
                    axes9[3].set_title('Sepsis Deaths in the Past Year (Proportion)')
                    axes9[3].set_xlabel('Time (Years)')
                    axes9[3].set_ylabel('Sepsis deaths in past year / current population')
                    axes9[3].set_xlim(left=0)
                    axes9[3].set_ylim(bottom=0)
                    axes9[3].legend()
                    axes9[3].grid(True, alpha=0.3)
                else:
                    axes9[3].text(0.5, 0.5, 'No valid data to plot', ha='center', va='center')
                    axes9[3].set_title('Sepsis Deaths in the Past Year (Proportion)')
                    axes9[3].set_axis_off()
            else:
                axes9[3].text(0.5, 0.5, 'Proportion data not available', ha='center', va='center')
                axes9[3].set_title('Sepsis Deaths in the Past Year')
                axes9[3].set_axis_off()
        else:
            axes9[3].text(0.5, 0.5, 'Data not available', ha='center', va='center')
            axes9[3].set_title('Sepsis Deaths in the Past Year')
            axes9[3].set_axis_off()
        
        plt.tight_layout(rect=[0, 0, 1, 0.96])
        figure_path = _grouped_figure_path(9, config, run_identifier)
        savefig(figure_path, dpi=PLOT_DPI, bbox_inches=PLOT_BBOX)
        plt.close('all')
        del fig9, axes9
        gc.collect()
        print(f"[OK] Grouped figure 9 saved as '{figure_path.name}'")

    # --- Grouped Figure 10: Infections Prevented by Drug Analysis ---
    if config.create_grouped_figure_10:
        fig10, axes10 = plt.subplots(2, 1, figsize=(FIG_W, FIG_H * 1.2))  # Taller figure for better legend space
        fig10.suptitle('Figure 10: Infections Prevented by Drug Analysis', fontsize=16, fontweight='bold')
        
        prevention_cols = [col for col in df.columns if col.endswith('_infections_prevented_by_drug')]
        if prevention_cols:
            print("Processing infections prevented by drug data for Figure 10")
            
            # Extract bacteria names and calculate total preventions for sorting
            bacteria_preventions = []
            for col in prevention_cols:
                bacteria_name = col.replace('_infections_prevented_by_drug', '')
                total_preventions = df[col].sum()
                bacteria_preventions.append((bacteria_name, total_preventions, col))
            
            # Sort by total preventions (descending) to show most important bacteria first
            bacteria_preventions.sort(key=lambda x: x[1], reverse=True)
            
            # Generate colors for bacteria (same approach as other plots)
            n_bacteria = len(bacteria_preventions)
            colors = cm.tab20(np.linspace(0, 1, min(20, n_bacteria)))
            if n_bacteria > 20:
                extra_colors = cm.tab20b(np.linspace(0, 1, min(20, n_bacteria-20)))
                colors = np.vstack([colors, extra_colors])
            if n_bacteria > 40:
                extra_colors2 = cm.tab20c(np.linspace(0, 1, n_bacteria-40))
                colors = np.vstack([colors, extra_colors2])
            
            # Top panel: Individual bacteria lines (show top 15)
            plotted_count = 0
            max_lines = 15  # Limit for readability
            
            for i, (bacteria_name, total_preventions, col) in enumerate(bacteria_preventions):
                if plotted_count >= max_lines:
                    break
                
                if total_preventions > 0:  # Only plot bacteria that had some preventions
                    # Clean bacteria name for legend
                    clean_name = bacteria_name.replace('_', ' ').title()
                    plotted = plot_segmented_series(
                        axes10[0],
                        series=pd.Series(df[col], index=df.index),
                        color=colors[i % len(colors)],
                        label=f"{clean_name} ({total_preventions})",
                        separate_policy_labels=False,
                    )
                    if plotted:
                        plotted_count += 1
            
            axes10[0].set_title('Daily Infections Prevented by Drug Over Time\n(Top 15 bacteria by total preventions)')
            axes10[0].set_xlabel('Time (Years)')
            axes10[0].set_ylabel('Daily Preventions')
            axes10[0].set_ylim(bottom=0)
            axes10[0].grid(True, alpha=0.3)
            
            # Add legend with better positioning
            if plotted_count > 0:
                axes10[0].legend(bbox_to_anchor=(1.02, 1), loc='upper left', fontsize=8)
            
            # Removed the inset summary box to keep the plot uncluttered
            
            # Bottom panel: Total preventions across all bacteria
            total_preventions_per_day = sum_rows(prevention_cols)

            if plot_segmented_series(
                axes10[1],
                series=total_preventions_per_day,
                color='darkgreen',
                label='Total All Bacteria',
            ):
                axes10[1].set_title('Total Daily Infections Prevented by Drug Over Time\n(All bacteria combined)')
                axes10[1].set_xlabel('Time (Years)')
                axes10[1].set_ylabel('Total Daily Preventions')
                axes10[1].set_ylim(bottom=0)
                axes10[1].grid(True, alpha=0.3)
                axes10[1].legend()
            else:
                axes10[1].text(0.5, 0.5, 'Total prevention data\nnot available', ha='center', va='center', fontsize=12, color='gray')
                axes10[1].set_axis_off()
            
            # Removed the inset summary box to keep the plot uncluttered
            
        else:
            # Show message if no prevention data available
            for i in range(2):
                axes10[i].text(0.5, 0.5, 'Infection prevention data\nnot available', 
                              ha='center', va='center', fontsize=12, color='gray')
                axes10[i].set_axis_off()
        
        plt.tight_layout(rect=[0, 0, 0.85, 0.96])  # Leave space for legend
        figure_path = _grouped_figure_path(10, config, run_identifier)
        savefig(figure_path, dpi=PLOT_DPI, bbox_inches=PLOT_BBOX)
        plt.close('all')
        del fig10, axes10
        gc.collect()
        print(f"[OK] Grouped figure 10 saved as '{figure_path.name}'")

    # --- Grouped Figure 11: Policy Comparison — Infection Deaths from 2024 Onwards ---
    if config.create_grouped_figure_11:
        MIN_YEAR_POLICY = 2024 - config.start_year  # simulation years elapsed at 2024
        POLICY_COMPARE_COLORS = [
            'tab:blue', 'tab:orange', 'tab:green', 'tab:red',
            'tab:purple', 'tab:brown', 'tab:pink', 'tab:cyan',
        ]
        SEPSIS_COL         = 'deaths_sepsis_past_year'
        NON_SEPSIS_COL     = 'deaths_infection_non_sepsis_past_year'
        SEPSIS_PROP_COL    = 'deaths_sepsis_past_year_proportion'
        NON_SEPSIS_PROP_COL = 'deaths_infection_non_sepsis_past_year_proportion'

        fig11, (ax_plot11, ax_table11) = plt.subplots(1, 2, figsize=(FIG_W, FIG_H))
        fig11.suptitle(
            'Figure 11: Infection Deaths by Policy from 2024',
            fontsize=16, fontweight='bold',
        )

        have_data = (
            'policy_option' in df.columns
            and 'time_in_years' in df.columns
            and SEPSIS_COL in df.columns
            and NON_SEPSIS_COL in df.columns
        )

        if have_data:
            available_policies = sorted(
                df['policy_option'].dropna().unique().tolist(),
                key=_policy_sort_key,
            )
            # Both panels start in 2024. A short run may contain none of
            # those days, even though it has valid observations for earlier years.
            have_prop = SEPSIS_PROP_COL in df.columns and NON_SEPSIS_PROP_COL in df.columns
            columns = ['time_in_years', SEPSIS_COL, NON_SEPSIS_COL]
            if have_prop:
                columns.extend([SEPSIS_PROP_COL, NON_SEPSIS_PROP_COL])
            table_rows = []
            compare_from_2027 = False
            for idx, policy_value in enumerate(available_policies):
                mask = (
                    (df['policy_option'] == policy_value)
                    & (df['time_in_years'] >= MIN_YEAR_POLICY)
                    & np.isfinite(df['time_in_years'])
                    & df[SEPSIS_COL].notna()
                    & df[NON_SEPSIS_COL].notna()
                )
                seg = df.loc[mask, columns].sort_values('time_in_years')
                if seg.empty:
                    continue
                # Convert to double before adding the start year so that a
                # rounded elapsed day near a year boundary stays in its year.
                x = seg['time_in_years'].astype(float) + config.start_year
                start_year, end_year = int(np.floor(x.iloc[0])), int(np.floor(x.iloc[-1]))
                years = str(start_year) if start_year == end_year else f"{start_year}-{end_year}"
                policy_label = _policy_label(policy_value)
                counts = seg[SEPSIS_COL] + seg[NON_SEPSIS_COL]
                table_rows.append([policy_label, years, f"{counts.mean():,.1f}"])

                combined = seg[SEPSIS_PROP_COL] + seg[NON_SEPSIS_PROP_COL] if have_prop else counts
                if not combined.notna().any():
                    continue
                y_smooth = combined.rolling(
                    window=SMOOTHING_WINDOW_DAYS, min_periods=1, center=True
                ).mean()
                ax_plot11.plot(
                    x.values,
                    y_smooth.values,
                    color=POLICY_COMPARE_COLORS[idx % len(POLICY_COMPARE_COLORS)],
                    linewidth=2,
                    label=f"{policy_label} ({years})",
                )
                compare_from_2027 |= policy_value != 0 and start_year >= 2027

            if ax_plot11.lines:
                ax_plot11.set_title('Sepsis and other infection deaths in the past year')
                ax_plot11.set_xlabel('Calendar Year')
                ax_plot11.set_ylabel('Deaths / current population' if have_prop else 'Deaths')
                ax_plot11.set_xlim(left=2024)
                ax_plot11.set_ylim(bottom=0)
                ax_plot11.legend()
                ax_plot11.grid(True, alpha=0.3)
                if compare_from_2027:
                    ax_plot11.axvline(2027, color='gray', linestyle='--', linewidth=1, alpha=0.7)
                    ax_plot11.text(
                        2027.05,
                        ax_plot11.get_ylim()[1] * 0.98,
                        'policy comparison period starts',
                        color='gray',
                        fontsize=8,
                        va='top',
                    )
            else:
                ax_plot11.text(0.5, 0.5, 'No valid data for 2024+', ha='center', va='center')
                ax_plot11.set_title('Infection Deaths by Policy')
                ax_plot11.set_axis_off()

            ax_table11.axis('off')
            if table_rows:
                tbl = ax_table11.table(
                    cellText=table_rows,
                    colLabels=['Policy', 'Available Years', 'Mean trailing-year deaths'],
                    loc='center',
                    cellLoc='center',
                )
                tbl.auto_set_font_size(False)
                tbl.set_fontsize(11)
                tbl.scale(1.2, 2.0)
                ax_table11.set_title('Mean trailing-year infection deaths by policy', pad=20)
            else:
                ax_table11.text(0.5, 0.5, 'No observations from 2024 onward', ha='center', va='center')
        else:
            ax_plot11.text(0.5, 0.5, 'Policy or death data not available', ha='center', va='center')
            ax_plot11.set_axis_off()
            ax_table11.text(0.5, 0.5, 'Policy or death data not available', ha='center', va='center')
            ax_table11.set_axis_off()

        plt.tight_layout(rect=[0, 0, 1, 0.96])
        figure_path = _grouped_figure_path(11, config, run_identifier)
        savefig(figure_path, dpi=PLOT_DPI, bbox_inches=PLOT_BBOX)
        plt.close('all')
        del fig11, ax_plot11, ax_table11
        gc.collect()
        print(f"[OK] Grouped figure 11 saved as '{figure_path.name}'")

    # --- Grouped Figure 12: Rise of Global Drug Resistance Over Time ---
    if config.create_grouped_figure_12:
        # Identify all per-bacteria-drug infected-with-any-r-positive columns
        # Column naming: {bacteria_slug}_infected_with_any_r_positive_{drug_slug}
        # Matching infected denominator: {bacteria_slug}_currently_infected
        marker = '_infected_with_any_r_positive_'
        anyr_cols = [c for c in df.columns if marker in c]

        def begin_figure():
            # Only the in-memory reductions can run early. Finish 2–11 before
            # opening this canvas or consulting the original calibration cache.
            if before_last is not None:
                before_last()
            figure, axes = plt.subplots(1, 3, figsize=(FIG_W + 8, FIG_H // 2 + 2))
            figure.suptitle(
                'Figure 12: Rise of Global Infection Drug Resistance Over Time',
                fontsize=14, fontweight='bold',
            )
            return figure, axes

        if anyr_cols and 'time_in_years' in df.columns:
            # Match each any_r_positive column with its infected denominator column.
            pair_entries = []
            for col in anyr_cols:
                bact_slug, drug_slug = col.split(marker, 1)
                # Hospital and community counts partition the global count.
                # Including them again would also repeat each denominator.
                if drug_slug.startswith(('hospital_', 'community_')):
                    continue
                denom_col = f'{bact_slug}_currently_infected'
                if denom_col in df.columns:
                    pair_entries.append({
                        'numerator_col': col,
                        'denominator_col': denom_col,
                        'bacteria_slug': bact_slug,
                        'drug_slug': drug_slug,
                        'canonical_bacteria_slug': _canonicalize_bacteria_slug(bact_slug),
                        'normalized_drug_slug': _normalize_drug_slug(drug_slug),
                    })

            if pair_entries:
                native = native_reductions and not policy_rows
                daily = _native_pair_percentages(df, pair_entries) if native else None
                if daily is not None:
                    vol_weighted_pct, unweighted_pct = daily
                else:
                    numerator_cols = [entry['numerator_col'] for entry in pair_entries]
                    denominator_cols = [entry['denominator_col'] for entry in pair_entries]

                    # --- Volume-weighted metric ---
                    # Σ(resistant person-days) / Σ(infected person-days) across all pairs.
                    # Bacteria/drugs with many infections dominate — epidemiologically natural.
                    total_resistant = sum_rows(numerator_cols)
                    total_infected  = sum_rows(denominator_cols)
                    vol_weighted_pct = safe_divide(total_resistant, total_infected) * 100.0

                    # --- Unweighted (pair-mean) metric over all modelled pairs ---
                    # For each bacteria–drug pair compute resistance % independently, then
                    # average across pairs. Every pair counts equally regardless of infection
                    # volume — highlights pairs where resistance is high even if infections are rare.
                    pair_pct_sum = pd.Series(0.0, index=df.index, dtype=float)
                    pair_pct_count = pd.Series(0.0, index=df.index, dtype=float)
                    for entry in pair_entries:
                        pair_pct = pd.Series(
                            safe_divide(df[entry['numerator_col']], df[entry['denominator_col']]) * 100.0,
                            index=df.index,
                        )
                        valid_mask = pair_pct.notna()
                        pair_pct_sum = pair_pct_sum.add(pair_pct.where(valid_mask, 0.0), fill_value=0.0)
                        pair_pct_count = pair_pct_count.add(valid_mask.astype(float), fill_value=0.0)
                    unweighted_pct = pair_pct_sum.div(pair_pct_count.where(pair_pct_count > 0.0))

                fig12, (ax12_vol, ax12_unw, ax12_cal) = begin_figure()
                # Use the snapshot's eligible pairs. The chart still has its own
                # trailing window, unlike the fixed years in the snapshot.
                calibration_pair_entries = []
                resistance_benchmark = (benchmark or get_resistance_benchmark_table)(config)
                if resistance_benchmark is not None:
                    resistance_table = resistance_benchmark.get('data')
                    if isinstance(resistance_table, pd.DataFrame) and not resistance_table.empty:
                        eligible_rows = _infection_benchmark_pairs(resistance_table)
                        eligible_pairs = {
                            (
                                _canonicalize_bacteria_slug(_slugify_value(str(row.get('Bacteria', '')))),
                                _normalize_drug_slug(str(row.get('Drug', ''))),
                            )
                            for _, row in eligible_rows.iterrows()
                        }
                        calibration_pair_entries = [
                            entry
                            for entry in pair_entries
                            if (entry['canonical_bacteria_slug'], entry['normalized_drug_slug']) in eligible_pairs
                        ]

                benchmark_pair_mean_pct = None
                if calibration_pair_entries:
                    # Expand a sparse annual window only when the longer
                    # window contributes additional observations.
                    primary_window_days = 365
                    expanded_window_days = 365 * (
                        max(0, int(getattr(config, 'calibration_window_years_before', 0)))
                        + max(0, int(getattr(config, 'calibration_window_years_after', 0)))
                        + 1
                    )
                    low_sample_threshold = 50.0
                    rolling = None
                    if daily is not None:
                        rolling = _native_pair_percentages(
                            df, calibration_pair_entries,
                            windows=(primary_window_days, expanded_window_days, low_sample_threshold),
                        )
                    if rolling is not None:
                        _, benchmark_pair_mean_pct = rolling
                    else:
                        calibration_sum = pd.Series(0.0, index=df.index, dtype=float)
                        calibration_count = pd.Series(0.0, index=df.index, dtype=float)

                        def trailing_sum(series, window):
                            if not policy_rows:
                                return series.rolling(window=window, min_periods=1).sum()
                            return pd.concat([
                                series.loc[rows].rolling(window=window, min_periods=1).sum()
                                for rows in policy_rows
                            ]).reindex(series.index)

                        # Every drug for one bacterium uses the same infected counts.
                        # Keep both windows local to this figure and preserve pair order.
                        rolling_denominators = {}
                        for entry in calibration_pair_entries:
                            numerator_series = pd.to_numeric(df[entry['numerator_col']], errors='coerce')
                            denominator_col = entry['denominator_col']
                            if denominator_col not in rolling_denominators:
                                denominator_series = pd.to_numeric(df[denominator_col], errors='coerce')
                                primary_den = trailing_sum(denominator_series, primary_window_days)
                                expanded_den = None
                                if expanded_window_days > primary_window_days:
                                    expanded_den = trailing_sum(denominator_series, expanded_window_days)
                                rolling_denominators[denominator_col] = (primary_den, expanded_den)
                            primary_den, expanded_den = rolling_denominators[denominator_col]

                            primary_num = trailing_sum(numerator_series, primary_window_days)
                            selected_pct = primary_num.div(primary_den.where(primary_den > 0.0)) * 100.0
                            selected_den = primary_den

                            if expanded_den is not None:
                                expanded_num = trailing_sum(numerator_series, expanded_window_days)
                                expanded_pct = expanded_num.div(expanded_den.where(expanded_den > 0.0)) * 100.0

                                needs_expanded = selected_pct.isna() | (selected_den < low_sample_threshold)
                                use_expanded = needs_expanded & expanded_pct.notna() & (
                                    expanded_den > selected_den.fillna(0.0)
                                )
                                selected_pct = selected_pct.where(~use_expanded, expanded_pct)

                            valid_mask = selected_pct.notna()
                            calibration_sum = calibration_sum.add(selected_pct.where(valid_mask, 0.0), fill_value=0.0)
                            calibration_count = calibration_count.add(valid_mask.astype(float), fill_value=0.0)

                        benchmark_pair_mean_pct = calibration_sum.div(
                            calibration_count.where(calibration_count > 0.0)
                        )

                cal_year_fmt = plt.FuncFormatter(
                    lambda v, _: str(int(round(v + config.start_year)))
                )

                # -- Left panel: volume-weighted --
                plotted_vol = plot_segmented_series(
                    ax12_vol,
                    series=vol_weighted_pct,
                    color='darkred',
                    label='Volume-weighted %',
                    min_year=1.0,
                    separate_policy_labels=True,
                )
                if plotted_vol:
                    ax12_vol.xaxis.set_major_formatter(cal_year_fmt)
                    ax12_vol.set_xlabel('Calendar Year')
                    ax12_vol.set_ylabel('Infection Resistance (%)')
                    ax12_vol.set_title('Volume-weighted\n(Σ resistant / Σ infected person-days)')
                    ax12_vol.set_ylim(bottom=0)
                    ax12_vol.legend()
                    ax12_vol.grid(True, alpha=0.3)
                    ax12_vol.text(
                        0.01, 0.97,
                        'High-burden pathogens dominate the average',
                        transform=ax12_vol.transAxes,
                        fontsize=8, va='top', color='gray',
                    )
                else:
                    ax12_vol.text(0.5, 0.5, 'No valid data', ha='center', va='center')
                    ax12_vol.set_axis_off()

                # -- Middle panel: unweighted pair mean across all modelled pairs --
                plotted_unw = plot_segmented_series(
                    ax12_unw,
                    series=unweighted_pct,
                    color='steelblue',
                    label='All-pair mean %',
                    min_year=1.0,
                    separate_policy_labels=True,
                )
                if plotted_unw:
                    ax12_unw.xaxis.set_major_formatter(cal_year_fmt)
                    ax12_unw.set_xlabel('Calendar Year')
                    ax12_unw.set_ylabel('Infection Resistance (%)')
                    ax12_unw.set_title('Unweighted pair mean\n(all modelled bacteria-drug pairs)')
                    ax12_unw.set_ylim(bottom=0)
                    ax12_unw.legend()
                    ax12_unw.grid(True, alpha=0.3)
                    ax12_unw.text(
                        0.01, 0.97,
                        'Rare-pathogen / low-use-drug pairs weighted equally to common ones',
                        transform=ax12_unw.transAxes,
                        fontsize=8, va='top', color='gray',
                    )
                else:
                    ax12_unw.text(0.5, 0.5, 'No valid data', ha='center', va='center')
                    ax12_unw.set_axis_off()

                # Right panel uses a rolling unweighted mean over benchmark pairs.
                if benchmark_pair_mean_pct is not None:
                    plotted_cal = plot_segmented_series(
                        ax12_cal,
                        series=benchmark_pair_mean_pct,
                        color='seagreen',
                        label='Benchmark pair mean %',
                        min_year=1.0,
                        already_smoothed=True,
                        separate_policy_labels=True,
                    )
                    if plotted_cal:
                        ax12_cal.xaxis.set_major_formatter(cal_year_fmt)
                        ax12_cal.set_xlabel('Calendar Year')
                        ax12_cal.set_ylabel('Infection Resistance (%)')
                        ax12_cal.set_title('Rolling resistance in benchmark pairs')
                        ax12_cal.set_ylim(bottom=0)
                        ax12_cal.legend()
                        ax12_cal.grid(True, alpha=0.3)
                        ax12_cal.text(
                            0.01, 0.97,
                            'Trailing year, with a longer window for sparse pairs'
                            if expanded_window_days > primary_window_days else 'Trailing year',
                            transform=ax12_cal.transAxes,
                            fontsize=8, va='top', color='gray',
                        )
                    else:
                        ax12_cal.text(0.5, 0.5, 'No valid data', ha='center', va='center')
                        ax12_cal.set_axis_off()
                else:
                    ax12_cal.text(
                        0.5,
                        0.5,
                        'Calibration benchmark pairs\nnot available',
                        ha='center',
                        va='center',
                    )
                    ax12_cal.set_axis_off()
            else:
                fig12, (ax12_vol, ax12_unw, ax12_cal) = begin_figure()
                for ax in (ax12_vol, ax12_unw, ax12_cal):
                    ax.text(0.5, 0.5,
                        'No matching infected columns found\n'
                        '(need {bacteria}_infected_with_any_r_positive_{drug}\n'
                        'and {bacteria}_currently_infected columns)',
                        ha='center', va='center')
                    ax.set_axis_off()
        else:
            fig12, (ax12_vol, ax12_unw, ax12_cal) = begin_figure()
            for ax in (ax12_vol, ax12_unw, ax12_cal):
                ax.text(0.5, 0.5, 'Resistance or time data not available', ha='center', va='center')
                ax.set_axis_off()

        plt.tight_layout(rect=[0, 0, 1, 0.92])
        figure_path = _grouped_figure_path(12, config, run_identifier)
        savefig(figure_path, dpi=PLOT_DPI, bbox_inches=PLOT_BBOX)
        plt.close('all')
        del fig12, ax12_vol, ax12_unw, ax12_cal
        gc.collect()
        print(f"[OK] Grouped figure 12 saved as '{figure_path.name}'")
