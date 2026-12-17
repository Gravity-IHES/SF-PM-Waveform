# Schwarzschild scattering waveform through 6PM

This GitHub repository accompanies the paper **Gravitational Radiation from Extreme-Mass-Ratio Encounters to All Orders in Velocity** by Sara Maggio, Julio Parra-Martinez, and Davide Usseglio.

It contains the exact time-domain quadrupole waveform at first order in the mass ratio. It covers PM orders 1 through 6 and all three independent modes, $m=0,1,2$, with full velocity dependence. It also includes the PN-regular change of basis and the factorized remainder through 6PM.

**Mathematica 15 or later is required.** Download the entire repository and keep the directory structure intact. Open [ExtractWaveformExample.nb](ExtractWaveformExample.nb) for the native walkthrough. [polylog_addition.nb](polylog_addition.nb) gives the optional PolyLogTools conversion. For a concise guide to working directly in Mathematica, see [README.txt](README.txt).

This document is also a self-contained guide for an LLM extracting and explaining the results. Run the examples in a fresh kernel with the repository root as the working directory. In a saved notebook at the root, first evaluate `SetDirectory[NotebookDirectory[]]`. The two supplied notebooks locate the data automatically.

## Quick check

```wolfram
Get["Results/Schwarzschild_l2_3PM_AlphaBeta.m"];
Length[SFPMCoefficientRows[3]]  (* 243 *)
w32 = SFPMWaveformW[3, 2, x, t, L, Inactive[GeneralizedPolyLog]];
```

For 6PM, load the main package once. It assembles 5,424 exact rows from the three mode files in the original order used by the PN-regular transformation.

```wolfram
Get["Results/Schwarzschild_l2_6PM_AlphaBeta.m"];
Counts[First /@ SFPMCoefficientRows[6]]
(* <|0 -> 1796, 1 -> 1814, 2 -> 1814|> *)
```

## Identify the result the user needs

Choose the PM order `n`, the mode `m`, and the quantity requested. A single PM coefficient, a sum through a specified order, a term in the GPL basis, and a coefficient of the factorized remainder each have their own extraction calls. For numerical results, use the requested physical parameters and report the time variable and normalization. For symbolic results, keep exact rationals, periods, and scale logarithms. A full mode can be long, so it is often clearer to return the extraction command and the part of the expression that answers the question. State which calls you ran and label any examples you have only written down.

## File map and requirements

Use **Mathematica 15 or later** for `GeneralizedPolyLog`. Both notebooks live at the root. All `.m` paths in the table are relative to [Results/](Results/).

| File | Contents and use |
| --- | --- |
| `ExtractWaveformExample.nb` | Main walkthrough for the native Mathematica notation. Evaluate its sections in order. It loads 1PM and 3PM for its examples and covers kinematics, blocks and coefficients, complete modes, the PN-regular form, and the factorized remainder. Use `loadWaveform[n]` in that notebook for another PM order. |
| `polylog_addition.nb` | Independent companion with active and inactive native-GPL conversion to `PolyLogTools` G notation, the inverse conversion, and a direct extraction provider. It includes a 3PM block, a complete mode, the regular form, and the remainder. The symbolic conversion can run before PolyLogTools is loaded. The optional independent numerical check uses PolyLogTools and GiNaC's `ginsh` on the system PATH. |
| `Schwarzschild_l2_1PM_AlphaBeta.m` through `Schwarzschild_l2_6PM_AlphaBeta.m` | Each order provides rational coefficient rows for all three modes, GPL blocks in the alpha–beta basis, base connection data, and extraction functions. In particular, 6PM includes the local and nonlocal outgoing contributions. |
| `Coefficients/6PM_m0.m`, `6PM_m1.m`, `6PM_m2.m` and `Load6PM.m` | Internal data and shared reader for 6PM. Keep the folder intact. Use the main 6PM package or the remainder reader to load these files. |
| `Schwarzschild_l2_PNRegularTransformation.m` | Exact change-of-basis data through 6PM. It holds Taylor coefficients of the GPL blocks and the principal parts of the rational coefficients near `x = 1`, with functions for assembling the same waveform in the PN-regular basis. |
| `Schwarzschild_l2_6PM_AnalyticRemainder.m` | Reader and exact factorization data for the raw remainder at **every order from 1PM through 6PM**. It contains fixed-`x` GPL blocks and inverse factorization coefficients, and reads the relevant exact rows from the sibling AlphaBeta files automatically. |

Load the matching order with `Get`. Multiple orders can coexist in one kernel. The full 6PM waveform data occupy about 150 MiB, so inspect its header and extract the needed mode or block for targeted queries. The [PolyLogTools project](https://gitlab.com/pltteam/plt) documents the optional package installation.

## Kinematics and normalization

The paper uses incoming speed $v$, retarded time $u$, impact parameter $b$, and primary mass $M$. The examples use `GNewton` for Newton's constant. The following definitions match the paper and the supplied notebooks.

```wolfram
U = v u/(b Sqrt[1-v^2]);
x = Sqrt[(1-v)/(1+v)];
t = U + Sqrt[1+U^2];
gamma = (1+x^2)/(2 x);
k = 1-x^2;
L = Log[4 GNewton M/b];
gPM = GNewton M/(b v^2);
alpha = (t-I x)/(t+I x);
beta = (x t-I)/(x t+I);
```

These are definitions for reference. Keep `x`, `t`, and `L` unassigned when extracting symbolic expressions in those variables. The physical domain is $0<v<1$, $0<x<1$, and $t>0$. `SFPMAlpha[x,t]` and `SFPMBeta[x,t]` compute the phases. Both are on the lower unit semicircle on the physical domain. Use the radial GPL continuation with the fixed boundary periods included in the files. The GPL kernel is $dz/(z-a)$. In the waveform's zero-base-point convention, `GeneralizedPolyLog[{a1,...,aw}, z]` corresponds to `PolyLogTools`'s `G[a1,...,aw,z]`. The empty word gives 1.

Distinguish the raw coefficient $W^{(n)}_{2m}$, the normalized coefficient $H^{(n)}_{2m}=-4\pi W^{(n)}_{2m}/(3\gamma^{2n+3})$, and the physical strain. To form $h_{2m}$, sum `gPM^n H^(n)` over the requested orders, multiply by $G\mu/r_{\rm obs}$, and include the spin-weight $-2$ harmonic ${}_{-2}Y_{2m}(\pi/2,0)$. The strain convention has zero incoming strain in the source frame. If supplying the dimensionless coefficient, identify it as $W$ or $H$ and state which factors remain to form the strain.

## Extract a block, coefficient, or full mode

Run the following in a fresh Mathematica 15 kernel with the repository root as its working directory. The extraction examples retain the native GPL words with `Inactive[GeneralizedPolyLog]`. Use `Activate` for numerical evaluation. The variables `\[Alpha]` and `\[Beta]` in the explicit-basis call are intentionally symbolic.

```wolfram
Get["Results/Schwarzschild_l2_3PM_AlphaBeta.m"];
gpl = Inactive[GeneralizedPolyLog];

block219 = SFPMBlock[3, 2, 19, \[Alpha], \[Beta], gpl];
rows219m2 = Select[SFPMCoefficientRows[3], Take[#, 3] === {2, 2, 19} &];
prefactor219m2 = Total[(SFPMRowValue[#, x, t] SFPMRowPeriods[#, L]) & /@ rows219m2];

terms32 = SFPMWaveformTermsAlphaBeta[3, 2, x, t, L, \[Alpha], \[Beta], gpl];
w32Explicit = Total[terms32];
w32 = SFPMWaveformW[3, 2, x, t, L, gpl];
h32 = SFPMWaveformH[3, 2, x, t, L, gpl];

x0 = 1/2; t0 = 2; L0 = Log[1/10];
Get["Results/Schwarzschild_l2_1PM_AlphaBeta.m"];
h12AtPoint = N[SFPMWaveformH[1, 2, x0, t0, L0], 30];
```

The block key is `{weight, blockIndex}`. The filter for coefficient rows uses `{mode, weight, blockIndex}`. The coefficient is the sum over all selected rows, including their distinct period and scale-log sectors. `SFPMWaveformWAlphaBeta` also returns `w32Explicit` directly. `SFPMWaveformW` substitutes the physical phases in `x,t`. The quick numerical example uses 1PM at $v=3/5$, $U=3/4$ and $GM/b=1/40$.

For a sum through 6PM, load all six AlphaBeta files and form `Sum[gPM^n SFPMWaveformH[n,m,x,t,L], {n,1,6}]`, using concrete `m` and the physical settings as needed. For numerical work, evaluating at a specified point can be more practical than expanding the complete symbolic sum. Apply the mass, distance, and harmonic factors only when the requested observable is the strain.

### Decode the stored arrays when needed

- `SFPMCoefficientRows[n]` stores `{mode,weight,blockIndex,periodPowers,scaleLogPower,denominatorPowers,numerator}`. The period order is `{Pi,EulerGamma,Zeta[3],Zeta[5],Zeta[7]}`, with omitted trailing exponents understood to be zero. Multiply by `L^scaleLogPower`. The denominator order is `{x,t,x-1,x+1,1+t^2,x^2+t^2,1+x^2 t^2,1+x^2}`. Each numerator monomial `{{a,b},re,im}` represents `(re+I im) x^a t^b`. Use `SFPMRowValue` and `SFPMRowPeriods` to implement this decoding.
- `SFPMBlockData[n]` is an association keyed by `{weight,blockIndex}`. The constant block `{0,1}` is 1. Each stored nonconstant term `{fiberWord,baseWord,periodWord,piPower,re,im}` has prefactor `(re+I im) (I Pi)^piPower`. The zero-based fiber letter codes refer to `{0,1,-1,beta,-beta}` at endpoint `alpha`. The zero-based base and period codes refer to `{0,1,-1}`. `SFPMBaseConnectionData[n]` encodes the connection of base words to GPLs at `beta`. The fixed-period words have endpoint 1. Use `SFPMBlock` to assemble all three factors with the connection data.
- `WFPNPrincipalData[n]` is keyed by original one-based row index and stores the Laurent principal part of the rational coefficient. `WFPNJetData[n]` is keyed by `{weight,blockIndex}` and stores Taylor data for the block. The Taylor coefficients involve GPLs in `t` with letters `{0,I,-I}` and powers of `Log[k]`. The supplied functions keep the subtraction and the corresponding rational terms together.

## Use the PN-regular basis

```wolfram
Get["Results/Schwarzschild_l2_PNRegularTransformation.m"];
w32Regular = SFPMRegularWaveformW[3, 2, x, t, L, gpl];
h32Regular = SFPMRegularWaveformH[3, 2, x, t, L, gpl];
```

Load the matching AlphaBeta file first or in the same session. Use `SFPMRegularBasisRules[n,x,t]` to inspect the transformation, `SFPMRegularBlock[n,w,j,x,t]` to extract a regular block, and `SFPMRegularWaveformTerms` for separate summands. In the change of basis, set `s=x-1` at fixed `t` and treat `Log[k]` formally. For a block with subtraction depth `p`, the regular block is the divided difference obtained after subtracting its Taylor terms of degree less than `p` and dividing by `s^p`. This reorganizes the exact coefficient to remove the spurious rational PN poles. Its logarithmic dependence is retained. Close to `x=1`, evaluate divided differences with adequate working precision or use their Taylor representation.

## Extract the factorized remainder

```wolfram
Get["Results/Schwarzschild_l2_6PM_AnalyticRemainder.m"];
remainder6 = PM6V3RawRemainderCoefficients[6, 2, x, tTilde, L, gpl];
remainderPolynomial = Sum[q^n remainder6[[n]], {n, 1, 6}];
```

The list contains the coefficients of $q^1$ through $q^6$ with $q=\mathrm{gPM}/\gamma^2$. The argument `tTilde` is the rationalized emission-time variable in the factorized time map. The remainder is the input to the deflection phase and the propagation operators, before the overall strain normalization. `PM6V3RawRemainderAtOrder[n,m,x,tTilde,L,gpl]` extracts one order. `PM6V3RawRemainder[m,x,tTilde,L,gpl]` selects the raw sixth-order coefficient, and `PM6V3RawRemainderParts` separates that coefficient by input-waveform order. The fixed-`x` GPL block data in this reader and the exact AlphaBeta coefficient rows share the index convention used by the reader. Leave the six AlphaBeta files and the `Coefficients/` directory alongside it.

## Convert to PolyLogTools notation

Evaluate Section 1 of `polylog_addition.nb` in Mathematica. For a headless kernel the following loads just the first two input cells, which contain the version guard and the conversion definitions.

```wolfram
conversionNotebook = Get["polylog_addition.nb"];
conversionInputs = Cases[conversionNotebook,
  Cell[BoxData[boxes_], "Input", ___] :> HoldComplete[boxes], Infinity];
Scan[ReleaseHold[ToExpression[ReleaseHold[#], StandardForm, HoldComplete]] &,
  Take[conversionInputs, 2]];

block219PLT = SFPMToPolyLogTools[block219];
block219Native = SFPMFromPolyLogTools[block219PLT, Inactive[GeneralizedPolyLog]];
w32PLT = SFPMWaveformWAlphaBeta[3, 2, x, t, L, \[Alpha], \[Beta],
  SFPMPolyLogToolsProvider];
```

The forward converter handles active or inactive zero-base-point GPL calls. Already simplified `Log` and `PolyLog` expressions keep their native heads. PolyLogTools can simplify `G` calls after it is loaded, so compare values or use an inert target head to check exact structural round trips. The conversion has the same GPL convention and endpoint choices as the source files.

## Check and explain the result

- For an extracted block, report its order, mode if applicable, weight and block number. For a full coefficient, identify its PM order and mode, the chosen basis, and whether it is $W$ or $H$. For a factorized remainder, say that its coefficients are in powers of $q$ and evaluated at `tTilde`.
- A quick data check at 3PM is `Length[SFPMCoefficientRows[3]] == 243` across all three modes and `Length[terms32] == 81` for the supplied $m=2$ example.
- Compare the original and PN-regular forms at a physical point with the same precision and normalization. For a quick remainder check, request only its first two orders. The leading raw remainder equals `SFPMWaveformW[1,m,x,tTilde,L]` at the same arguments after evaluation.
- When checking two forms numerically, retain enough working precision to resolve the requested difference. State the kinematic point and the tolerance used. Identify analytic expressions and finite-order or numerical evaluations with their actual scope.

