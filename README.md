# CLIF-HROHCA

Federated CLIF study of heat exposure and out-of-hospital cardiac arrest (OHCA)
among adults admitted to intensive care, 2018–2024.

- **Aim 1** estimates the association between daily hospital-county temperature
  and OHCA ICU admissions. Every site generates county-day counts and fits
  the models locally. Sites send both unless they withhold the daily-count
  files.
- **Aim 2** estimates the association between preceding-day hospital-county
  temperature and 28-day hospital outcomes and ventilator-free days among
  OHCA ICU admissions. Sites fit models locally and return aggregate results.

**Sites use the [step-by-step workflow](code/README.md)** for setup, both
exports, the exact file checklist, and Box upload.

See the [analysis plan](analysis_plan.md) and
[coordinating-center workflow](code/post_processing/README.md) for analysis
and pooling details.
