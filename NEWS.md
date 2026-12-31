# stdReg2 1.0.8
* Bugfix: bread/meat in standardize_glm variance calculation. Thanks @lorenzoFabbri
* Bugfix: standardize_glm standard errors for the means were wrong when clusterid or case_control = TRUE was used, or the outcome model was misspecified, because of a sign error (since 1.0.5)
* Bugfix: standardize_glm and standardize_gee with clusterid, and standardize_coxph, gave incorrect results without warning when data was a tibble (with measure = "rmean" also for a data.table)

# stdReg2 1.0.7
* setDtthreads for examples

# stdReg2 1.0.6
* Remove dependence on AF for example datasets


# stdReg2 1.0.5
* Switch to sandwich package for calculation of estimating equations for glms. Was giving incorrect results for noncanonical link functions. Thanks @snhansen

# stdReg2 1.0.4
* minor tweak to documentation 

# stdReg2 1.0.3
* bugfix -- standard error calculation in standardized_coxph for survival probabilities for factors or dummy variables. Thanks @dominicmagirr for the report
* bugfix -- add tidy method for std_custom
* Improved documentation of return objects

# stdReg2 1.0.2
* bugfixes -- warning from model.matrix
* added support for factors in glm methods

# stdReg2 1.0.1

* Documentation improvements
* add progressbar argument to standardize and standardize_level

# stdReg2 1.0.0

* Initial CRAN submission.
