Schwarzschild scattering waveform through 6PM
=============================================

This GitHub repository accompanies the paper
"Gravitational Radiation from Extreme-Mass-Ratio Encounters to All Orders in Velocity"
by Sara Maggio, Julio Parra-Martinez, and Davide Usseglio.

This folder contains the exact quadrupolar scattering waveform at first
order in the mass ratio. It covers PM orders 1 through 6 and the modes
m = 0, 1, 2 at full velocity dependence.

If you are working directly in Mathematica, use this README.txt. If you
want to give the folder to a large language model (LLM) and work with it to
extract or understand the expressions, include README.md. It gives the
LLM the file map, conventions, and runnable extraction examples. Each
guide can be used on its own with the ancillary files.

Getting started
---------------
Use Mathematica 15 or later. Download and unpack the whole repository or
clone it. Keep the two notebooks next to Results/. Open the native
notebook first and evaluate the sections in order. All results are in
Wolfram Language files and can be loaded directly.

  ExtractWaveformExample.nb     Native GeneralizedPolyLog examples
  polylog_addition.nb           Conversion to and from PolyLogTools
  Results/                      Six waveform packages and two companion
                                packages for the regular basis and remainder
  Results/Coefficients/         Three 6PM mode files and their shared loader

For a quick test in a fresh kernel, start in the repository root. In a
saved notebook at the root, run SetDirectory[NotebookDirectory[]] first.
Run the following two lines.

  Get["Results/Schwarzschild_l2_3PM_AlphaBeta.m"];
  Length[SFPMCoefficientRows[3]]

The expected result is 243 across the three modes. For the 6PM check run

  Get["Results/Schwarzschild_l2_6PM_AlphaBeta.m"];
  Counts[First /@ SFPMCoefficientRows[6]]

The expected counts are 1796, 1814 and 1814 for m = 0, 1 and 2.
The loader reassembles the mode data in the row order required by the
PN-regular transformation. Keep all four files in Results/Coefficients/
together. Load the waveform package even if you only need one mode.

Work with the Mathematica notebooks
-----------------------------------
  ExtractWaveformExample.nb
    Start here for native Mathematica notation. Evaluate the sections in
    order. The notebook loads the 1PM and 3PM files for its examples. It
    shows the kinematic variables, extraction of an individual function
    block and its rational coefficient, assembly of a full mode, the
    PN-regular transformation, and the factorized remainder. Use
    loadWaveform[n] in that notebook to load another order.

  polylog_addition.nb
    Open this notebook independently and evaluate its sections in order.
    It defines SFPMToPolyLogTools[expr], SFPMFromPolyLogTools[expr], and
    SFPMPolyLogToolsProvider. The first converts native GPLs to G notation
    and the second converts G calls back. The provider can be passed as
    the final argument of a waveform extraction function to create G
    calls directly. The optional package-based numerical check uses
    PolyLogTools and the GiNaC executable ginsh on PATH. The conversion
    helpers can generate the G notation before PolyLogTools is loaded.
    PolyLogTools installation instructions are at https://gitlab.com/pltteam/plt.

Conventions used by the files
----------------------------
n labels the PM order, m labels the quadrupole mode, v is the incoming
speed, u is retarded time, b is the impact parameter, and M is the primary
mass. GNewton denotes Newton's constant in the Wolfram Language examples.

  U = v u/b                       x = Sqrt[(1-v)/(1+v)]
  t = (U + Sqrt[U^2+1-v^2])/Sqrt[1-v^2]
  gamma = (1+x^2)/(2 x)            k = 1-x^2
  L = Log[4 GNewton M/b]           gPM = GNewton M/(b v^2)
  alpha = (t-I x)/(t+I x)          beta = (x t-I)/(x t+I)

The physical domain is 0 < v < 1, 0 < x < 1, and t > 0. SFPMAlpha[x,t]
and SFPMBeta[x,t] give the physical phases. Both are on the lower unit
semicircle. The data use radial continuation with the fixed boundary
periods included. The GPL kernel is dz/(z-a). The native call
GeneralizedPolyLog[{a1,...,aw}, z] corresponds to PolyLogTools`G[a1,...,aw,z]
for the zero-base-point words in the waveform. The empty word gives 1.

W is the raw dimensionless coefficient. H includes the normalization
H^(n) = -4 Pi W^(n)/(3 gamma^(2n+3)). To obtain h_(2m), sum gPM^n H^(n)
over the requested PM orders and multiply by GNewton mu/rObs and the
equatorial spin-weight -2 harmonic with indices (2,m), evaluated at
(Pi/2,0). Here mu is the projectile mass and rObs the observer distance.
The supplied modes use the source frame and zero incoming strain.

Waveform files and how to extract a mode
---------------------------------------
Schwarzschild_l2_1PM_AlphaBeta.m through Schwarzschild_l2_6PM_AlphaBeta.m
each contain one PM order and all three supplied modes. Load the order
you need with Get. Files for different orders can coexist in one kernel.
The 6PM package includes the local and nonlocal outgoing contributions.
Its data total about 150 MiB. Start with a lower order for a quick test.

With the repository root as the working directory, try these Wolfram
Language commands. The semicolons suppress long symbolic output.

  Get["Results/Schwarzschild_l2_3PM_AlphaBeta.m"];
  gpl = Inactive[GeneralizedPolyLog];
  block219 = SFPMBlock[3, 2, 19, \[Alpha], \[Beta], gpl];
  w32 = SFPMWaveformWAlphaBeta[3, 2, x, t, L, \[Alpha], \[Beta], gpl];
  h32 = SFPMWaveformH[3, 2, x, t, L, gpl];
  Get["Results/Schwarzschild_l2_1PM_AlphaBeta.m"];
  N[SFPMWaveformH[1, 2, 1/2, 2, Log[1/10]], 30]

The block key {2,19} means weight 2, block number 19. The vector of
terms for a mode comes from SFPMWaveformTermsAlphaBeta. Use
SFPMWaveformW[n,m,x,t,L] when you want the raw coefficient with the
physical phases substituted. Pass an inactive GPL head to inspect the
words, or accept the active defaults for evaluation. The quick numerical
example uses the 1PM coefficient at v = U = 3/5 and GNewton M/b = 1/40.

The .m files store exact rational data and functions that assemble them.
SFPMCoefficientRows[n] uses the row layout

  {mode, weight, blockIndex, periodPowers, scaleLogPower,
   denominatorPowers, numerator}

The period exponents refer to {Pi,EulerGamma,Zeta[3],Zeta[5],Zeta[7]},
with omitted trailing exponents understood to be zero. The denominator
exponents refer to {x,t,x-1,x+1,1+t^2,x^2+t^2,1+x^2 t^2,1+x^2}.
A numerator term {{a,b},re,im} means (re+I im) x^a t^b. Use
SFPMRowValue[row,x,t] for the rational function and
SFPMRowPeriods[row,L] for the periods and the factor L^scaleLogPower.
Sum all rows for the selected mode and block to get its coefficient.

SFPMBlockData[n] is keyed by {weight,blockIndex}. The constant block is
{0,1}, whose value is 1. Each stored nonconstant block term has the form
{fiberWord,baseWord,periodWord,piPower,re,im}. It carries the coefficient
(re+I im) (I Pi)^piPower. Fiber words have endpoint alpha and encode
{0,1,-1,beta,-beta} by indices 0 through 4. Base and fixed-period words
encode {0,1,-1} by indices 0 through 2. SFPMBaseConnectionData[n] supplies
the connection coefficients for converting the base words to GPLs at beta.
Fixed-period words have endpoint 1. SFPMBlock assembles these factors.

PN-regular basis
----------------
Schwarzschild_l2_PNRegularTransformation.m provides an exact change of
basis through 6PM. It encodes the rational Laurent principal parts in
WFPNPrincipalData and the GPL Taylor coefficients in WFPNJetData at
x = 1, with t fixed and Log[k] kept formal. The resulting divided
differences remove spurious rational poles in the PN limit. The regular
waveform still has exact velocity dependence and can contain logarithms.

  Get["Results/Schwarzschild_l2_PNRegularTransformation.m"];
  w32Regular = SFPMRegularWaveformW[3, 2, x, t, L, gpl];

Load the matching AlphaBeta file as in the example above. Use
SFPMRegularWaveformH for the H normalization, SFPMRegularBasisRules for
the change-of-basis rules, and SFPMRegularBlock for a specific block. For
numerical evaluation very near x = 1, use adequate working precision or
a Taylor evaluation of the divided differences.

Factorized remainder
--------------------
Schwarzschild_l2_6PM_AnalyticRemainder.m supplies the remainder for all
orders 1PM through 6PM and all three modes. It contains fixed-x GPL basis
data and the coefficients of the inverse factorization operators. The
reader combines them with the exact coefficient rows from the sibling
AlphaBeta files. The nth remainder coefficient uses waveform orders 1
through n. The reader loads the needed rows automatically.

  Get["Results/Schwarzschild_l2_6PM_AnalyticRemainder.m"];
  remainder = PM6V3RawRemainderCoefficients[6, 2, x, tTilde, L, gpl];
  remainderPolynomial = Sum[q^n remainder[[n]], {n, 1, 6}];

Here tTilde is the dimensionless emission-time variable in the factorized
time map. The ordered list contains the coefficients of q^1 through q^6,
where q = gPM/gamma^2. The polynomial is the remainder before application
of the phase, propagation operators and overall strain normalization.
For just one order use PM6V3RawRemainderAtOrder[n,m,x,tTilde,L,gpl]. The
short call PM6V3RawRemainder[m,x,tTilde,L,gpl] returns just the raw 6PM
coefficient. PM6V3RawRemainderParts separates the contributions to that
coefficient by input order. For a quick check, use nMax = 2 and verify
that the leading remainder equals SFPMWaveformW at the same time argument.

