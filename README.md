# BVD importation

This repository contains the code and data necessary to replicate the analysis from our Research Letter entitled “Estimating the short-term risk of Bundibugyo virus disease importation into Singapore in August 2026.” The code was adapted from a report published by the European Centre for Disease Prevention and Control on 15 June 2026 (https://www.ecdc.europa.eu/en/publications-data/estimation-importation-risk-bundibugyo-virus-eueea-june-2026).

•	1_get_deaths.R: this script downloads the cumulative confirmed deaths data from the INSP GitHub repo and formats it into weekly incidence.
•	2_get_pop.R: this script computes the population size for the compartmental model for the healthzones in the outbreak region.
•	3_run_model.R: this script runs the stochastic compartmental model. It also generates Figure 1 in our paper as well as additional figures that were not published.
•	4_run_sensitivity.R: this script runs the sensitivity analysis on the reporting of deaths. 
•	helper.R: this script contains two functions from the code provided with the ECDC report for the gamma distribution.
•	model.R: this script contains the odin2 model.
•	model_rho.R: this script contains the odin2 model for the sensitivity analysis on the reporting of deaths. There is an additional parameter, rho, for the proportion of deaths that are reported. 
•	insp_deaths_from_live_dataset_12Aug.RDS: this is a historical version of the cumulative deaths dataset downloaded on August 12, 2026 from the INSP GitHub repo.
•	weekly_death_data12Aug.RDS: this is the formatted and cleaned version of the historical dataset above (generated in the “1_get_deaths.R” script)
•	sim_results_daily4wkforecast12Aug_AH.RDS: model simulation results. This file is generated in the “3_run_model.R” script. 
•	world_pop.csv: this file was downloaded from the INSP GitHub repo. Used in the “2_get_pop.R” script.
