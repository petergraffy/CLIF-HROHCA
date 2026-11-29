# CLIF-HROHCA analysis plan

The shared cohort uses CLIF 2.1 adult ICU hospitalizations with hospital
admission dates in 2018–2024. Probable OHCA requires present-on-admission
cardiac arrest, a qualifying care pathway, and ICU entry within 24 hours
of hospital admission. Both aims assign exposure using the county of the
first ICU hospital. When recorded ICU entry precedes hospital admission,
use first ICU entry as the hospital admission timestamp and set the elapsed
time to zero before assigning the admission date. Report the number of
corrected hospitalizations in the cohort flow.

## Aim 1. Daily OHCA ICU admissions

The primary model estimates the cumulative OHCA ICU admission count ratio
at 30°C versus 20°C over lag days 0–5. Site-specific quasi-Poisson distributed
lag nonlinear models use a common temperature spline with interior knots
at 0°C, 15°C, and 25°C and boundaries at −40°C and 45°C. Models adjust for
maximum relative humidity, secular and seasonal time trends, calendar year,
day of week, and county where a site covers multiple counties. Site-level
contrasts are pooled by random-effects meta-analysis.

Related analyses fit all-ICU counts and OHCA counts with the log of total
ICU admissions as an offset. The daily LGHAP PM₂.₅ sensitivity compares
adjusted and baseline models on the same county-days. Other analyses
evaluate 31–35°C where supported, whole-degree references from 15–25°C,
lag-specific and cumulative estimates, shorter lag refits, and the stricter
ED-pathway OHCA phenotype. Exploratory interaction models compare temperature
associations by age, sex, and race using subgroup-specific ICU denominators
for the offset models. Sites complete coverage calendars to distinguish
confirmed zero-count days from days with unknown or incomplete reporting.
All sites fit the same site-specific models. Sites that keep daily counts
local return model summaries for the same pooling analysis.

## Aim 2. Hospital outcomes through ICU day 28

Outcomes are measured from ICU entry. Cause-specific Cox models estimate
associations with hospital death, hospice, discharge home, and other live
discharge. Analyses also estimate ventilator-free days and report unadjusted
Aalen–Johansen curves and adjusted day-28 risk differences. The primary
temperature contrast is 30°C versus 20°C on the day before hospital
admission. Adjustment includes age, sex, race, ethnicity, Charlson
comorbidity, calendar year, season, and humidity. Sensitivities include
the stricter ED pathway, exclusion of March 1, 2020 through December 31,
2021, and a 24-hour SOFA landmark.

See the [Aim 2 methods and manuscript plan](docs/aim2_revision.md) and
the [site return checklist](code/README.md#3-review-and-upload-to-box).
