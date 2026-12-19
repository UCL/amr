"""Observation-only overlays for V3 reporting.

The seven historical overlay tables and four source-shaped files are
generated or lack row-level provenance. See data/empirical/overlay_provenance_v1.csv
in the original model distribution. V3 has no approved file-based observations.
"""

from __future__ import annotations

import pandas as pd

from .normalizers import normalize_name_for_empirical_matching

OVERLAY_KEYS = (
    "drug_usage", "resistance", "incidence", "deaths",
    "drug_failure", "mic_values", "hospital_incidence",
)
OBSERVATION_FIELDS = (
    "overlay_provenance_class", "generated", "generation_method", "source_id",
    "source_url_or_doi", "reference_year", "uncertainty", "rationale", "last_reviewed",
)


def load_empirical_calibration_data() -> dict[str, None]:
    """Keep the plot API stable without loading placeholders or generating data.

    Adding a file in the working directory or naming a surveillance source
    cannot enable an overlay. A future observed dataset needs explicit review
    and registration before this loader can expose it.
    """
    return dict.fromkeys(OVERLAY_KEYS)


def observed_rows(frame: pd.DataFrame | None) -> pd.DataFrame | None:
    """Filter caller-supplied observations before grouping, averaging or plotting."""
    if frame is None or frame.empty or not frame.columns.is_unique:
        return None
    if not set(OBSERVATION_FIELDS).issubset(frame.columns):
        return None

    fields = frame.loc[:, list(OBSERVATION_FIELDS)].astype("string").fillna("")
    fields = fields.apply(lambda column: column.str.strip())
    eligible = (
        fields.ne("").all(axis=1)
        & fields["overlay_provenance_class"].eq("observed_comparison")
        & fields["generated"].str.lower().eq("false")
        & fields["generation_method"].eq("not_generated")
        & fields["source_url_or_doi"].str.fullmatch(
            r"(?i)(?:https?://[^\s/]+(?:/\S*)?|(?:doi:)?10\.\d{4,9}/\S+)"
        )
        & fields["reference_year"].str.fullmatch(r"\d{4}")
        & pd.to_datetime(fields["last_reviewed"], format="%Y-%m-%d", errors="coerce").notna()
    )
    if "eligible_as_observed_comparison" in frame:
        eligible &= frame["eligible_as_observed_comparison"].eq(True).fillna(False)
    return frame.loc[eligible].copy() if eligible.any() else None


def get_empirical_data_for_plot(empirical_df, drug=None, bacteria=None, region=None, metric_type=None, data_source=None):
    """
    Extract empirical data points for a specific drug/bacteria/region combination.
    If region=None, averages across all regions for global plots.
    Returns (years, means, p5, p95) for plotting.
    
    Args:
        empirical_df: The empirical data DataFrame
        drug: Drug name to filter by
        bacteria: Bacteria name to filter by  
        region: Region name to filter by
        metric_type: Metric type to filter by
        data_source: Source of empirical data ('drug_failure', 'mic_values', etc.) for context-aware name normalization
    """
    filtered_df = observed_rows(empirical_df)
    if filtered_df is None:
        return None, None, None, None

    if drug is not None:
        # Normalize drug name for matching
        normalized_drug = normalize_name_for_empirical_matching(drug, entity_type='drug', data_source=data_source)
        filtered_df = filtered_df[filtered_df['drug'] == normalized_drug]
    if bacteria is not None:
        # Normalize bacteria name for matching (context-aware)
        normalized_bacteria = normalize_name_for_empirical_matching(bacteria, entity_type='bacteria', data_source=data_source)
        filtered_df = filtered_df[filtered_df['bacteria'] == normalized_bacteria]
    if metric_type is not None:
        if 'metric' in filtered_df.columns:
            filtered_df = filtered_df[filtered_df['metric'] == metric_type]
    
    if len(filtered_df) == 0:
        return None, None, None, None
    
    # Handle regional filtering or averaging
    if region is not None:
        # Filter for specific region
        filtered_df = filtered_df[filtered_df['region'] == region]
        if len(filtered_df) == 0:
            return None, None, None, None
    else:
        # Average across all regions for global plots
        # Determine which columns to aggregate based on data type
        agg_dict = {}
        if 'mean' in filtered_df.columns:
            agg_dict['mean'] = 'mean'
        elif 'failure_rate' in filtered_df.columns:
            agg_dict['failure_rate'] = 'mean'
        elif metric_type and metric_type in filtered_df.columns:
            agg_dict[metric_type] = 'mean'
        
        # Add confidence interval columns if available
        if 'p5' in filtered_df.columns:
            agg_dict['p5'] = 'mean'
        if 'p95' in filtered_df.columns:
            agg_dict['p95'] = 'mean'
        
        if agg_dict:
            grouped = filtered_df.groupby('year').agg(agg_dict).reset_index()
            filtered_df = grouped
        else:
            return None, None, None, None
    
    # Sort by year and extract plotting data
    filtered_df = filtered_df.sort_values('year')
    
    # Convert absolute years to simulation years (simulation starts at 1930)
    sim_years = filtered_df['year'] - 1930
    
    # Handle different column names for different data types
    if 'mean' in filtered_df.columns:
        means = filtered_df['mean'].values
    elif 'failure_rate' in filtered_df.columns:
        means = filtered_df['failure_rate'].values
    elif metric_type and metric_type in filtered_df.columns:
        means = filtered_df[metric_type].values
    else:
        # Fallback: try to find a main value column
        value_cols = ['mean', 'failure_rate', 'mic50', 'incidence_per_1000_days']
        means = None
        for col in value_cols:
            if col in filtered_df.columns:
                means = filtered_df[col].values
                break
        if means is None:
            return None, None, None, None
    
    p5 = filtered_df['p5'].values if 'p5' in filtered_df.columns else None
    p95 = filtered_df['p95'].values if 'p95' in filtered_df.columns else None
    
    return sim_years, means, p5, p95
