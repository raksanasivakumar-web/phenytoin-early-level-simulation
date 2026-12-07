# Protocol (written 7 December 2026; unregistered; exploratory)

**Question.** In a patient with reduced phenytoin metabolic capacity, how far does a trough level at day 10 under-read the level the dose will eventually reach, and how often does it falsely reassure?

**Model.** One compartment; first-order absorption (ka 0.5 per h); Michaelis-Menten elimination; once-daily doses; Euler integration, step 0.05 h; daily trough taken at the end of each dosing interval.

**Reference parameters.** Vmax 6.12 mg/kg/day, Km 5.33 mg/L, V 0.61 L/kg, weight 65 kg (Alqahtani et al. 2019, a retrospective study of Saudi patients; the paper prints V as "L/h/kg", read here as L/kg). Odani et al. 1996 (Japanese patients; Vmax 9.80 mg/day/kg, Km 9.19 mg/L) shows that published values differ; it was not used in the simulation.

**Assumed, not sourced.** (1) The reduction of Vmax in cirrhosis: scenarios 0, 30, 50, 65 and 75%; the 65% main scenario follows the earlier version of this project. No study quantifying it was found in a short PubMed search. (2) ka 0.5 per h. (3) Bioavailability 100%; salt factor ignored (doses are phenytoin-equivalent). (4) Unbound fraction 0.20 in hypoalbuminaemia (reported unbound fraction is about 10% at normal albumin and higher when albumin is low; Baird-Lambert 1987, Peterson 1991). (5) 20% log-normal variability on Vmax, Km and V, independent. (6) Typical-value dose-finding with variability added afterwards.

**Window.** Free level 1-2 mg/L (Bachmann 1985 relates an unbound level of about 1 mg/L to a total of about 10 mg/L) divided by the unbound fraction of 0.20 gives a total trough of 5-10 mg/L.

**Outputs.** For each reduction and dose: trough at days 3, 5, 7, 10, 14, 28, 60, 180 and 730; steady-state trough where one exists; days to 90% of it; ratio of steady state to day 10. For 500 virtual patients (65% reduction; 50, 67, 75, 90, 100, 125 mg/day): share in the window at day 10 and day 180; share above the window; share above 20 mg/L at day 180; and the share with a day-10 trough inside or below the window but a day-180 trough above it ("early level misleads").

**Steady state.** Declared reached when the daily trough changes by less than 0.05%. When the dose exceeds the maximum elimination rate, no steady state exists and the level keeps rising.

**History.** This replaces an earlier 10-day version in which the parameters were chosen to keep a curve in range and the 100 mg/day arm was described as stabilised. A 60-day run showed that arm still climbing; the earlier conclusion is not supported.

**Limitations.** One published reference parameter set; no external clinical data; free-fraction handled as a fixed scenario rather than a function of albumin; no enzyme induction; no adherence variability; weight fixed at 65 kg. Simulation only.

**Amendment (7 December 2026, after the first run; exploratory).** After the main simulation, added: (1) a check of the R solver against an independent numerical solution (LSODA); (2) sensitivity analyses with the Odani 1996 parameter set, with the between-patient variability of Vmax and Km observed in Ludden et al. 1977 (12 patients), and with the mean parameters of Allen et al. 1979; (3) a monitoring analysis: for early sampling days 5 to 42, the cut-off that flags 90% of virtual patients whose day-180 trough exceeds 10 mg/L (training and separate test samples of 6,000 patients on 75-125 mg/day, 10% assay error), and the ROC AUC of single versus combined early levels. These were chosen after seeing the main results. Code: `verification_and_sensitivity.py` (Python).
