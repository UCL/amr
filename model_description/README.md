# Model descriptions

Use the edition that matches the simulation behind your results.

- [V3 technical description](v3/MODEL_DESCRIPTION.md) covers the historical
  baseline, daily update order, limitations, parameters and output fields.
  See [the manual guide](v3/README.md) to generate a local HTML copy.
- [V1 technical description](MODEL_DESCRIPTION.md) and [saved V1 HTML](MODEL_DESCRIPTION.html)
  describe the earlier model. The diagrams and scripts in this directory
  belong to that edition. Use the original checkout to reproduce its appendix.
- [Deferred extension note](DEFERRED_MODEL_EXTENSION.md) records unfinished
  work on V1. It does not describe V3's implementation status.

The two versions can share column names while measuring different quantities.
V3 changed hospital resistance profiles and local persistence. Check the
[report definitions](../docs/V3_REPORTS.md) before comparing results.
For exact settings, use the original run records and
[replay instructions](../README.md#replay-an-earlier-run).
