\name{prepare_lpdid}
\alias{prepare_lpdid}
\alias{evaluate_lpdid}
\title{Prepare Reusable Estimation Inputs}
\description{Compile treatment-independent inputs once and evaluate new assignments
or whole-cluster deletions while rebuilding treatment-dependent comparisons.}
\usage{
prepare_lpdid(data, y, time, unit = NULL, gvar = NULL, treatment = NULL,
  cluster = NULL, covariates = NULL, event_window = NULL, data_mode = "auto",
  weighting = "reweighted", covariate_lag = 1L)
evaluate_lpdid(prepared, assignment = NULL, omit = NULL, native = TRUE, horizons = TRUE)
}
\arguments{
\item{data}{Input data frame.}
\item{y,time,unit,gvar,treatment,cluster,covariates}{Column names as in fit.}
\item{event_window,data_mode}{Native event window and supported sampling mode.}
\item{weighting,covariate_lag}{Native pooled weighting and covariate timing.}
\item{horizons}{Retain individual horizon estimates and native standard errors.}
\item{prepared}{Unmodified result from prepare_lpdid. Rebuild after changing data or configuration.}
\item{assignment}{Optional cohort vector in sorted original-cluster order, preserving cohort counts.}
\item{omit}{Optional original cluster identifiers to delete.}
\item{native}{Compute the assignment-specific native variance. FALSE omits scores and variance but preserves the coefficient solve.}
}
\value{Preparation returns reusable sample inputs. Evaluation returns the estimate,
support, original observation and cluster counts, and requested native output.}
\details{Every assignment reconstructs its eligible controls, event support, and
weights. Deletions retain any supported surviving aggregate. Prepared objects are
owned by one sample and configuration and should not be modified.}
