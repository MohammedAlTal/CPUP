# Norman cohort audit

Cell and condition counts that establish the eligible Norman cohort.

[Analysis code](../README.md) · [Repository guide](../../README.md) · [Results and figures](../../stats/assay_audit/README.md)

## Python modules

| File | Description |
| --- | --- |
| [assay_audit_cohortAuditCli.py](assay_audit_cohortAuditCli.py) | Audit source counts and named parent support without measuring double responses. |
| [assay_audit_cohortAuditColumn.py](assay_audit_cohortAuditColumn.py) | Decode a required metadata field from a current or legacy H5AD file. |
| [assay_audit_cohortAuditCounts.py](assay_audit_cohortAuditCounts.py) | Check sparse count values in blocks and return cell and feature totals. |
| [assay_audit_cohortAuditExternal.py](assay_audit_cohortAuditExternal.py) | Count named conditions and apply the existing support rule to each external pair. |
| [assay_audit_cohortAuditNorman.py](assay_audit_cohortAuditNorman.py) | Reconcile the legacy Norman metadata with frozen parent, pair and control assignments. |
| [assay_audit_cohortAuditTargets.py](assay_audit_cohortAuditTargets.py) | Move a lone target into the first slot and alphabetize double targets. |
