"""Compatibility imports for earlier Stage 5B analysis scripts."""

if __package__:
    from .calibration_target_ranges import (
        DEATHS, HEADLINE, HOSPITAL, INCIDENCE, RIFAMYCINS, Estimate,
        paper_estimates as display_register, paper_estimates_enabled as enabled,
    )
else:
    from calibration_target_ranges import (
        DEATHS, HEADLINE, HOSPITAL, INCIDENCE, RIFAMYCINS, Estimate,
        paper_estimates as display_register, paper_estimates_enabled as enabled,
    )
