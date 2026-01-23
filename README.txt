This repository contains the code used for my Maths Degree Thesis
Modelos espacio-temporales para extremos en un marco bayesiano. 
Aplicación a extremos de temperatura.
Spatio-temporal models for extremes in a Bayesian framework.
Application to temperature extremes.
The text is available at the zaguan repository of Universidad de Zaragoza
https://zaguan.unizar.es/record/166435

Note: in order to clone the repo and use the files, you have to set the
path_to_repo
variable in every R file to the path to your folder extreme-inla where you
have cloned this repository. Be careful of other paths on the files.

Note: files marked with an asterisk (*) use heavy files not available in the
repository. These can be obtained as output of other files, and are mostly
model outputs or very big matrices not every laptop can handle.
The code to generate and save those files in the extreme-inla directory
is included along the src files, which are below listed in the best order
to run them.

The layout of files is as follows:
extreme-inla/
├── data		
│   ├── geo_peninsula_zones.csv	// geographic data of the 40 stations
│   ├── Grid_Esp_Pred.RData	// finer prediction grid
│   ├── grid.rds	// geographic variables on the finer prediction grid
│   ├── MJJAS.RData	// data (w/ ocurrence, threshold and excess variables)
│   ├── spain_coords.rds// draw Spain's silhouette
│   └── Tx_mat.csv	// max daily temperature over 40 stations, 1960-2024
├── plot_scripts	// scripts to draw the plots seen on the text
│   ├── EDA.R
│   ├── extremePlots.R
│   ├── matern.py
│   └── plot_spatial.R	//*plot spatial coefficients
└── src
    ├── dfcreation.R	// create MJJAS.RData from Tx_mat.csv and others
    ├── binomial_models.R	// definition and fit of ocurrence models
    ├── gpd_models.R		// definition and fit of some excess models
    ├── predict.R		//*prediction of parameters over finer grid
    ├── simprob.R		//*simulation (probability)
    ├── postprob.R		//*compute N_t(s), D_t(s), R_N(s) and R_D(s).
    ├── simulations.R		//*simulation (nº & duration of heat waves)
    └── postmat.R		//*compute p_{1960-1969} and p_{2015-2024}

