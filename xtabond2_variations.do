*===============================================================*
*  xtabond2 : Difference and System GMM                          *
*  Companion do-file for the slide deck                          *
*  Each section maps to one slide. Blocks run independently      *
*  once the SETUP block has been executed.                       *
*                                                                *
*  Dataset : Arellano & Bond (1991) UK firm employment panel     *
*  Author  : Noman Arshed  |  Econistics (econistics.com)        *
*===============================================================*

clear all
set more off

*---------------------------------------------------------------*
* SETUP : install the package and load the data                 *
*---------------------------------------------------------------*
capture which xtabond2
if _rc ssc install xtabond2, replace

webuse abdata, clear          // n=log emp, w=log wage, k=log capital, ys=log output
xtset id year                 // declare the panel: firm id over years

* quick look at the panel structure
xtdescribe
summarize n w k ys

* A note on the model used throughout
* DV          : n            (log employment)
* dynamic term: L.n          (treated as endogenous -> GMM-style)
* regressors  : w k ys       (current and lagged)
* time dummies: yr1978-yr1984 (strictly exogenous -> IV-style)


*===============================================================*
* SLIDE 5 : DIFFERENCE GMM vs SYSTEM GMM   (noleveleq)          *
*===============================================================*

* Difference GMM : first-differences away the fixed effect,
* uses lagged LEVELS as instruments. One equation only.
xtabond2 n L.n L(0/1).w L(0/2).(k ys) yr1978-yr1984, ///
    gmm(L.n) ///
    iv(L(0/1).w L(0/2).(k ys) yr1978-yr1984) ///
    noleveleq small

* System GMM : drop noleveleq. Stacks a LEVELS equation on top of
* the differenced one and instruments it with lagged DIFFERENCES.
* Helps when the series is persistent and lagged levels are weak.
xtabond2 n L.n L(0/1).w L(0/2).(k ys) yr1978-yr1984, ///
    gmm(L.n) ///
    iv(L(0/1).w L(0/2).(k ys) yr1978-yr1984) ///
    small robust


*===============================================================*
* SLIDE 6 : ONE-STEP vs TWO-STEP   (twostep)                    *
*===============================================================*

* One-step : weighting matrix is fixed, not data-driven.
xtabond2 n L.n L(0/1).w L(0/2).(k ys) yr1978-yr1984, ///
    gmm(L.n) iv(L(0/1).w L(0/2).(k ys) yr1978-yr1984) small

* Two-step : efficient weighting matrix from one-step residuals.
* Raw two-step SEs are biased downward, so always pair with robust,
* which triggers the Windmeijer finite-sample correction.
xtabond2 n L.n L(0/1).w L(0/2).(k ys) yr1978-yr1984, ///
    gmm(L.n) iv(L(0/1).w L(0/2).(k ys) yr1978-yr1984) ///
    twostep robust small


*===============================================================*
* SLIDE 7 : FIRST-DIFFERENCE vs ORTHOGONAL DEVIATIONS           *
*           (orthogonal)                                        *
*===============================================================*

* Default transformation is first differencing.
xtabond2 n L.n L(0/1).w L(0/2).(k ys) yr1978-yr1984, ///
    gmm(L.n) iv(L(0/1).w L(0/2).(k ys) yr1978-yr1984) ///
    noleveleq twostep robust small

* Forward orthogonal deviations subtract the mean of all FUTURE
* observations. Gaps cost fewer observations, so this is better
* for unbalanced or gappy panels.
xtabond2 n L.n L(0/1).w L(0/2).(k ys) yr1978-yr1984, ///
    gmm(L.n) iv(L(0/1).w L(0/2).(k ys) yr1978-yr1984) ///
    noleveleq orthogonal twostep robust small


*===============================================================*
* SLIDE 8 : TAMING INSTRUMENT PROLIFERATION   (lag, collapse)   *
*===============================================================*

* Full instrument set : count grows with T^2. Watch the
* "Number of instruments" line and the Hansen p-value.
xtabond2 n L.n L(0/1).w L(0/2).(k ys) yr1978-yr1984, ///
    gmm(L.n) iv(L(0/1).w L(0/2).(k ys) yr1978-yr1984) ///
    twostep robust small

* Restrict the lag range used to build GMM instruments.
xtabond2 n L.n L(0/1).w L(0/2).(k ys) yr1978-yr1984, ///
    gmm(L.n, lag(2 4)) iv(L(0/1).w L(0/2).(k ys) yr1978-yr1984) ///
    twostep robust small

* Collapse : one instrument per lag distance instead of one per
* period. The single most effective lever for instrument count.
xtabond2 n L.n L(0/1).w L(0/2).(k ys) yr1978-yr1984, ///
    gmm(L.n, collapse) iv(L(0/1).w L(0/2).(k ys) yr1978-yr1984) ///
    twostep robust small


*===============================================================*
* SLIDE 9 : gmm() SUBOPTIONS DEEP DIVE                          *
*===============================================================*

* Several variables instrumented GMM-style at once. Treat w and k
* as predetermined / endogenous alongside the lagged dependent.
xtabond2 n L.n L(0/1).w L(0/2).(k ys) yr1978-yr1984, ///
    gmm(L.n) iv(L(0/2).ys yr1978-yr1984) ///
    twostep robust small

* equation(diff) : put these GMM instruments only in the
* differenced equation (leaves the levels equation alone).
xtabond2 n L.n L(0/1).w L(0/2).(k ys) yr1978-yr1984, ///
    gmm(L.n, equation(diff)) iv(L(0/1).w L(0/2).(k ys) yr1978-yr1984) ///
    twostep robust small
	
xtabond2 n L.n L(0/1).w L(0/2).(k ys) yr1978-yr1984, ///
    gmm(L.n, equation(level)) iv(L(0/1).w L(0/2).(k ys) yr1978-yr1984) ///
    twostep robust small

* lag + collapse combined for a lean, robust instrument set.
xtabond2 n L.n L(0/1).w L(0/2).(k ys) yr1978-yr1984, ///
    gmm(L.(n w k), lag(2 3) collapse) iv(L(0/2).ys yr1978-yr1984) ///
    twostep robust small


*===============================================================*
* SLIDE 10 : iv() SUBOPTIONS                                    *
*===============================================================*

* equation(level) : force an exogenous regressor into the levels
* equation only.
xtabond2 n L.n L(0/1).w L(0/2).(k ys) yr1978-yr1984, ///
    gmm(L.n) ///
    iv(L(0/1).w L(0/2).k yr1978-yr1984) ///
    iv(L(0/2).ys, equation(level)) ///
    twostep robust small

* passthru : include an IV-style instrument WITHOUT first-differencing
* it for the difference equation.
xtabond2 n L.n L(0/1).w L(0/2).(k ys) yr1978-yr1984, ///
    gmm(L.n) ///
    iv(L(0/1).w L(0/2).k yr1978-yr1984) ///
    iv(L(0/2).ys, equation(diff) passthru) ///
    twostep robust small

xtabond2 n L.n L(0/1).w L(0/2).(k ys) yr1978-yr1984, ///
    gmm(L.n, split) ///
    iv(L(0/1).w L(0/2).k yr1978-yr1984) ///
    iv(L(0/2).ys) ///
    twostep robust small
	
	
	
*===============================================================*
* SLIDE 11 : STANDARD ERRORS AND SMALL-SAMPLE STATS            *
*           (robust, small)                                    *
*===============================================================*

* One-step, classical SEs. Sargan test is reported and valid
* under homoskedasticity.
xtabond2 n L.n L(0/1).w L(0/2).(k ys) yr1978-yr1984, ///
    gmm(L.n) iv(L(0/1).w L(0/2).(k ys) yr1978-yr1984) small

* One-step robust : heteroskedasticity-consistent SEs.
xtabond2 n L.n L(0/1).w L(0/2).(k ys) yr1978-yr1984, ///
    gmm(L.n) iv(L(0/1).w L(0/2).(k ys) yr1978-yr1984) robust small

* Two-step robust : Windmeijer-corrected SEs (the workhorse).
* Drop small to switch from t / F back to z / chi2 reporting.
xtabond2 n L.n L(0/1).w L(0/2).(k ys) yr1978-yr1984, ///
    gmm(L.n) iv(L(0/1).w L(0/2).(k ys) yr1978-yr1984) twostep robust

xtabond2 n L.n L(0/1).w L(0/2).(k ys) yr1978-yr1984, ///
    gmm(L.n) iv(L(0/1).w L(0/2).(k ys) yr1978-yr1984) twostep robust small
	
xtabond2 n L.n L(0/1).w L(0/2).(k ys) yr1978-yr1984, ///
    gmm(L.n) iv(L(0/1).w L(0/2).(k ys) yr1978-yr1984) twostep robust small h(3)
*===============================================================*
* SLIDE 12 : OTHER USEFUL SWITCHES                              *
*===============================================================*

* noconstant : drop the constant term.
xtabond2 n L.n L(0/1).w L(0/2).(k ys) yr1978-yr1984, ///
    gmm(L.n) iv(L(0/1).w L(0/2).(k ys) yr1978-yr1984) ///
    noconstant twostep robust small

* artests(3) : request autocorrelation tests up to order 3.
xtabond2 n L.n L(0/1).w L(0/2).(k ys) yr1978-yr1984, ///
    gmm(L.n) iv(L(0/1).w L(0/2).(k ys) yr1978-yr1984) ///
    artests(3) twostep robust small

* nodiffsargan : suppress the difference-in-Hansen / Sargan tables
* when the output gets long.
xtabond2 n L.n L(0/1).w L(0/2).(k ys) yr1978-yr1984, ///
    gmm(L.n) iv(L(0/1).w L(0/2).(k ys) yr1978-yr1984) ///
    nodiffsargan twostep robust small


*===============================================================*
* SLIDE 13 : READING THE DIAGNOSTICS                            *
*===============================================================*
* Run the workhorse spec and read the footer line by line:
*   AR(1)  : expect significant   (differencing induces it)
*   AR(2)  : expect NON-significant (p > 0.10) -> lags are valid
*   Hansen : expect NON-significant but NOT near 1.00
*            (a p-value of 1.00 flags too many instruments)
*   Diff-in-Hansen : validity of the extra system-GMM instruments
xtabond2 n L.n L(0/1).w L(0/2).(k ys) yr1978-yr1984, ///
    gmm(L.(n w k), collapse) iv(L(0/2).ys yr1978-yr1984) ///
    twostep robust small


*===============================================================*
* SLIDE 14 : THE WORKHORSE SPECIFICATION, ANNOTATED            *
*===============================================================*
* System GMM, two-step, Windmeijer SEs, collapsed instruments,
* finite-sample reporting. A defensible default starting point.
xtabond2 n L.n L(0/1).w L(0/2).(k ys) yr1978-yr1984, ///
    gmm(L.(n w k), collapse)          /// endogenous regressors, lean instrument set
    iv(L(0/2).ys yr1978-yr1984)       /// strictly exogenous controls
    twostep                           /// efficient weighting matrix
    robust                            /// Windmeijer-corrected SEs
    small                             /// t and F instead of z and chi2

*===============================================================*
* End of file                                                   *
*===============================================================*
