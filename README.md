# Phenytoin in cirrhosis: how misleading is an early trough level? A 180-day simulation of saturable elimination

R code, protocol and results for a simulation study. Simulation only; not a dosing or prescribing recommendation.

**Question.** With Michaelis-Menten elimination and a reduced maximum metabolic rate (as in cirrhosis), a trough level at day 10 can look in range while the level is still climbing towards a much higher steady state. How large is that gap, and how many virtual patients would an early level mislead?

**Main results (65 kg adult, Vmax reduced by 65%; 500 virtual patients; R run, seed 2026).** At 100 mg/day the median trough is 7.4 mg/L at day 10 and 11.9 mg/L at day 180. The share of patients inside a 5-10 mg/L total-level window falls from 68% at day 10 to 32% at day 180, and 42% have a day-10 level inside or below the window but a day-180 level above it. For the typical subject at 100 mg/day the trough is 7.6 mg/L at day 10 and 12.4 mg/L at steady state (1.6 times higher), reached after about 32 days to 90%. At 125 mg/day the population median at day 180 is 35 mg/L. The size of the Vmax reduction in cirrhosis is **assumed**, not taken from a source (scenarios 0, 30, 50, 65 and 75%).

**Correction (7 Dec 2026).** The first version of the script stopped the typical-subject simulation when the daily trough changed by less than 0.05%, which stops too early close to Vmax (125 mg/day at 65% reduction stopped at 42.6 mg/L; the true steady state is about 45 mg/L, reached 90% after about 220 days, not 162). The rule is now 0.0001% with up to 5000 days. Re-run done: 125 mg/day steady state 45.5 mg/L, 221 days to 90%.

**Verification and sensitivity.** `verification_and_sensitivity.py` (Python, numpy/scipy/pandas) checks the R results against a high-accuracy LSODA solution (max difference 0.035%) and repeats the population run with the Odani 1996 parameter set; results in `sensitivity_parameter_sets.csv`. Real between-patient variability from Ludden et al. 1977 (Table I, 12 patients: SD of ln Vmax 0.23, SD of ln Km 0.76, correlation 0.51) is in `sensitivity_variability_ludden.csv`; with it the early level misled in 23-36% of patients at 75-125 mg/day. With the Allen et al. 1979 mean parameters (low Km; `sensitivity_allen1979.csv`) the peak is about 50% at a dose ratio of 0.90. The effect is smaller with the Odani set (early level misleads in at most about 26% of patients, against about 43% with the main set).

**Monitoring analysis (substudy).** `followup_thresholds.csv` and `followup_rule_substudy.csv` (made by `verification_and_sensitivity.py`) give, for early sampling days 5 to 42, the cut-off that flags 90% of virtual patients whose day-180 trough will exceed 10 mg/L (6,000 test patients on 75-125 mg/day, Vmax reduced by 65%, 10% assay error), and the ROC AUC of single versus combined early levels. At day 10 the cut-off is 6.7 mg/L (specificity 91%), whereas the usual 10 mg/L flags only 43%; a second early level adds little. These are model results and hypotheses, not dosing advice.

**Run.** Open `phenytoin_early_level_simulation.R` in RStudio and Source (about 5-10 minutes, tidyverse only; `patchwork` is optional for the combined figure). Outputs go to `outputs/`. Protocol: `PROTOCOL.md`.

**Files.** `phenytoin_early_level_simulation.R` (main simulation, R); `verification_and_sensitivity.py` (solver check, sensitivity and monitoring analysis, Python); `PROTOCOL.md`; `typical_subject_grid.csv`, `population_65pct_vmax_reduction.csv` and `figure1_phenytoin_early_levels.png` (R run); `sensitivity_parameter_sets.csv`, `sensitivity_variability_ludden.csv`, `sensitivity_allen1979.csv`, `followup_thresholds.csv`, `followup_rule_substudy.csv` (Python run); `sessionInfo_phenytoin.txt`; `CITATION.cff`; `LICENSE`.

**Parameter sources.** All pharmacokinetic values and assumptions are listed in `PROTOCOL.md`.

## References

1. Alqahtani S, Alzaidi T, Alotaibi M, Alsultan A. Estimation of phenytoin pharmacokinetic parameters in Saudi epileptic patients. Pharmacology. 2019;104(1-2):60-66. doi:10.1159/000500314
2. Odani A, Hashimoto Y, Takayanagi K, et al. Population pharmacokinetics of phenytoin in Japanese patients with epilepsy: analysis with a dose-dependent clearance model. Biol Pharm Bull. 1996;19(3):444-448. doi:10.1248/bpb.19.444
3. Bachmann K, Sullivan TJ, Schwartz J, Jauregui L. A new approach to establishing individualized maintenance doses of phenytoin. Ther Drug Monit. 1985;7(4):391-400. doi:10.1097/00007691-198512000-00005
4. Baird-Lambert J, Manglick MP, Wall M, Buchanan N. Identifying patients who might benefit from free phenytoin monitoring. Ther Drug Monit. 1987;9(2):134-138. doi:10.1097/00007691-198706000-00002
5. Peterson GM, Khoo BH, von Witt RJ. Clinical response in epilepsy in relation to total and free serum levels of phenytoin. Ther Drug Monit. 1991;13(5):415-419. doi:10.1097/00007691-199109000-00004
6. Levy RH, Schmidt D. Utility of free level monitoring of antiepileptic drugs. Epilepsia. 1985;26(3):199-205. doi:10.1111/j.1528-1157.1985.tb05406.x
7. Ku LC, Wu H, Greenberg RG, et al. Use of therapeutic drug monitoring, electronic health record data, and pharmacokinetic modeling to determine the therapeutic index of phenytoin and lamotrigine. Ther Drug Monit. 2016;38(6):728-737. doi:10.1097/FTD.0000000000000354

AI assistance: Claude (Anthropic) was used in December 2026 to help write the code, find sources and draft the text. The author ran the code and checked the outputs.
8. Ludden TM, Allen JP, Valutsky WA, et al. Individualization of phenytoin dosage regimens. Clin Pharmacol Ther. 1977;21(3):287-293. doi:10.1002/cpt1977213287
9. Allen JP, Ludden TM, Burrow SR, et al. Phenytoin cumulation kinetics. Clin Pharmacol Ther. 1979;26(4):445-448. doi:10.1002/cpt1979264445
10. Wagner JG. J Pharmacokinet Biopharm. 1978;6(3):209-225. doi:10.1007/BF01312263
