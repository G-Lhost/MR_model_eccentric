(* ::Package:: *)

BeginPackage["EccentricMergerRingdown`"]


(* ::Title:: *)
(*Merger-ringdown trajectory and waveform for eccentric mass-asymmetric binaries*)


(* ::Text:: *)
(*After the separatrix crossing (lambda = 0, t = 0) the body follows the homoclinic orbit (final approach, FA), lingers at the double root r_star (transition) and plunges along the critical geodesic (PL). Composite model:*)
(*  radius  r(lambda) = r_FA(lambda) + r_PL(lambda) - r_star, calibrated so that r(lambda_H) = r_H     (Paper I)*)
(*  strain  h(u) = h_FA(u) + h_PL(u) - h_star(u)                                                         (Paper II, Section III)*)
(*where h_X(u) = epsilon e^(-i m dphi_X) hbar_X(u - dt_X) are the geodesic waveforms of DataReader, translated (Paper II), and h_star(u) = epsilon H_star e^(-i m (Omega_star u + phi_star)) is the circular mode on r_star.*)
(*E and L keep their separatrix values E_star = EnergyS[r_star], L_star = MomentumS[r_star].*)
(*The orbit is given by its eccentricity e_star (0 < e < 1) or its double root r_star (4 < r_star < 6). Schwarzschild only.*)
(**)
(*Examples (the set-up of Paper II, Sec. VI C, is psirs = Sqrt[epsilon]):*)
(*  traj = MergerTrajectory[6/10, Sqrt[10^-5], 10^-5];   traj["RadiusOfTime"][500]*)
(*  h = MergerWaveform[2, 2, 6/10, Sqrt[10^-5], 10^-5, "Trajectory" -> traj];   h[500]*)
(*  MergerParameters[traj] // Dataset*)


(* ::Chapter:: *)
(*Begin package*)


(* === Public interface === *)


(* ===== SETTINGS ===== *)

$Spin::usage =
  "$Spin is the black-hole spin (default 0). Only $Spin = 0 is usable end to end.";

$FluxDirectories::usage =
  "$FluxDirectories lists the directories searched for the flux tables (default: Fluxes/ next to \
this package, then the package folder).";

SetFluxDirectories::usage =
  "SetFluxDirectories[{dir, ...}] sets $FluxDirectories and clears the flux caches.";


(* ===== SEPARATRIX ORBIT ===== *)

SeparatrixRadius::usage =
  "SeparatrixRadius[e] returns the double root r_* = (6 + 2 e)/(1 + e).";

SeparatrixEccentricity::usage =
  "SeparatrixEccentricity[rs] returns e_*, the inverse of SeparatrixRadius.";

SeparatrixData::usage =
  "SeparatrixData[orbit] returns <|\"Radius\", \"Eccentricity\", \"SemiLatusRectum\", \
\"Energy\", \"AngularMomentum\", \"Frequency\", \"Period\", \"Lyapunov\" (Mino e-folding \
time Gamma_*), \"LyapunovExponent\" (e-folding rate in t), \"Apoapsis\"|>.";

LambdaApoapsis::usage =
  "LambdaApoapsis[orbit, psirs] returns the Mino time of apoapsis (negative if already past).";

LambdaSharp::usage =
  "LambdaSharp[orbit, psirs, epsilon] returns lambda_# (Paper I), the onset of plunge, \
where the transition solution crosses r_*. Same options as DeltaSharp.";


(* ===== TRANSITION ===== *)

DeltaSharp::usage =
  "DeltaSharp[orbit, psirs] returns Delta_#, the excess of E - Omega_* L (per unit mass \
ratio, Paper I) gained along the final approach, from the phase psirs to r_* (Paper I); 
integrated from the flux tables (infinity + horizon). For \
psirs -> 0+ this is Delta_#(0+); for other phases the flux integral need not equal the change \
of the orbital constants (Paper II, Sec. VI B).\n\
Option \"Method\" -> \"Mino\" (default, integral over Mino time) | \"Radius\" (integral over r) | \
\"Table\" (Delta_#(0+) of Paper II, Table III, interpolated in e_*; independent of psirs and \
valid for psirs -> 0+, e.g. psirs = Sqrt[epsilon]).";

DeltaSharpMino::usage =
  "DeltaSharpMino[orbit, psirs] is DeltaSharp integrated over Mino time.";

DeltaSharpRadius::usage =
  "DeltaSharpRadius[orbit, psirs] is DeltaSharp integrated over r.";

TransitionVelocity::usage =
  "TransitionVelocity[orbit, psirs] returns vhat_# = v_#/Sqrt[epsilon] < 0 (Paper I; \
Paper II): r - r_* ~ Sqrt[epsilon] vhat_# Gamma_* Sinh[(lambda - lambda_#)/Gamma_*] \
across the transition. Same options as DeltaSharp.";

LightRingDelay::usage =
  "LightRingDelay[orbit, epsilon, vhat] returns lambda_LR^G - lambda_ap = \
Gamma_* (-Log[epsilon] + beta_*), the Mino-time delay between the apoapsis of the homoclinic \
geodesic and the light ring of the critical plunge, with \
vhat = TransitionVelocity[orbit, psirs].";


(* ===== TRAJECTORY ===== *)

MergerTrajectory::usage =
  "MergerTrajectory[orbit, psirs, epsilon] returns the composite merger trajectory as an \
Association: parameters, Mino-time and t landmarks (\"LambdaSharp\", \"TimeSharp\", \
\"LambdaLightRing\", \"TimeLightRing\", ...), \"Markers\", functions of lambda \
(\"RadiusOfLambda\", \"TimeOfLambda\", ...) and of t (\"LambdaOfTime\", \"RadiusOfTime\", \
\"OrbitalFrequencyOfTime\", ...).\n\
Options: \"Method\" (DeltaSharp), \"HorizonOffset\" -> 10^-15, \"MaxTime\" -> 10^9, \"Refine\" -> 2.";

MergerMarkers::usage =
  "MergerMarkers[obj, domain, names] returns {{x, label}, ...} for the \"Markers\" option of \
PubPlots. obj: a trajectory or a MergerWaveformParts output; domain: \"Time\" | \"Lambda\" | \
\"ExtendedLambda\" (the axis of \"LambdaExtension\" -> \"LightRing\"); \
names: list of \"Apoapsis\", \"Sharp\", \"LightRing\", \"Horizon\", or All \
(default {\"Sharp\", \"LightRing\"}). Option \"Labels\" -> <|name -> LaTeX|> overrides labels.";

MergerParameters::usage =
  "MergerParameters[obj] keeps the numerical entries (nested Associations included) of a \
trajectory or of a MergerWaveformParts output, e.g. MergerParameters[traj] // Dataset.";


(* ===== WAVEFORM ===== *)

DoubleRootWaveform::usage =
  "DoubleRootWaveform[l, m, orbit, part] returns the master function of the circular mode on r_*, \
u -> K_* /W(m Omega_*) Exp[-I m Omega_* u] for m > 0 (K_* and 1/W from DataReader`coeffstar; \
phi_* = 0: multiply by Exp[-I m phi_*]), and psi_{l,-m} = (-1)^m Conjugate[psi_{l,m}] for m < 0. \
Multiply by DataReader`StrainFactor[l, m, part] to get h/epsilon. part = \"In\" (default) | \"Up\".";

ComputeShifts::usage =
  "ComputeShifts[traj, tp0, phip0] returns the time and phase translations of the geodesic \
waveforms: <|\"FinalApproach\", \"Plunge\" (each \"TimeShift\" dt_X, \
\"PhaseShift\" dphi_X, \"ClockOffset\" c_X), \"PhiStar\" (Eq. 47), \"LightRingDelay\" (Eq. 100), ...|>. \
tp0, phip0: t_p and phi_p at lambda = 0 (default 0).";

MergerWaveformParts::usage =
  "MergerWaveformParts[l, m, orbit, psirs, epsilon] returns the pieces of the composite \
strain h_lm/epsilon (Paper II, Section III): \"FinalApproach\" (h_hom), \"Plunge\" (h_pl), \"UCO\" \
(h_star) and \"Composite\" = h_hom + h_pl - h_star, as functions of u; their alignment \
(\"Shifts\", \"CircularAmplitude\" = H_star, \"AlignmentCheck\"), the data windows, \
the \"Markers\" (u_ap = dt_hom, u_LR = dt_pl; u_# = t_p(lambda_#)) and the \
\"Trajectory\". Same options as MergerWaveform.";

MergerWaveform::usage =
  "MergerWaveform[l, m, orbit, psirs, epsilon] returns the composite strain h_lm/epsilon = \
h_hom + h_pl - h_star (Paper II, Sec. III) as a function of u (or of lambda).\n\
Options: \"Part\" -> \"In\" (infinity, function of u) | \"Up\" (horizon, function of v); \"Domain\" -> \"Time\" | \"Lambda\"; \
\"LambdaExtension\" -> \"LightRing\" | None; \"DeltaOmega\" -> 1/2000, \"NCutHomoclinic\" -> 21, \
\"NCutPlunge\" -> 12; \"InitialTime\" -> 0, \"InitialAzimuth\" -> 0 (t_p, phi_p at lambda = 0); \
\"Trajectory\" -> Automatic | a MergerTrajectory output; the options of MergerTrajectory.";


(* ===== FLUX TABLES ===== *)

AvailableFluxEccentricities::usage =
  "AvailableFluxEccentricities[] returns the eccentricities with both infinity and \
horizon flux tables.";

TotalFlux::usage =
  "TotalFlux[quantity, orbit, sr] returns r -> infinity + horizon flux of \"energy\" or \
\"momentum\" on the radial branch sr = +1 | -1.";

FluxRadialRange::usage =
  "FluxRadialRange[orbit] returns the radial interval covered by all the flux tables of \
this orbit, or $Failed.";


(* ::Chapter:: *)
(*Begin private*)


Begin["`Private`"]


(* ::Section:: *)
(*Dependencies and settings*)


(* DataReader.wl declares the context DataReader` and loads Geodesics`. *)
If[! MemberQ[$Packages, "DataReader`"], Quiet[Check[Get["DataReader`"], Null]]];
If[! MemberQ[$Packages, "Geodesics`"], Quiet[Check[Get["Geodesics`"], Null]]];

EccentricMergerRingdown::noreader =
  "DataReader.wl is not loaded: waveforms are unavailable (trajectories are not affected).";
EccentricMergerRingdown::nogeod =
  "Geodesics.wl is not loaded: the waveform alignment needs Geodesics`tp, \[Phi]p and \[Phi]0.";
EccentricMergerRingdown::badorbit =
  "`1` is neither an eccentricity in (0, 1) nor a double root r_* in (4, 6).";
EccentricMergerRingdown::badphase =
  "psirs = `1` is a multiple of 2 Pi: the body starts on r_* and lambda_a is infinite.";

$Spin = 0;

$PackageDirectory = Which[
  StringQ[$InputFileName] && $InputFileName =!= "", DirectoryName[$InputFileName],
  True, Directory[]];

$FluxDirectories = {FileNameJoin[{$PackageDirectory, "Fluxes"}], $PackageDirectory};

(* f[x_?NumericQ] := body, packaged as a symbol: safe in Plot and storable in an Association *)
numericFunction[f_] := Module[{g}, g[x_?NumericQ] := f[x]; g];

(* drops memoised values (literal left-hand sides), keeps the pattern definitions *)
clearMemo[f_Symbol] := (DownValues[f] = Select[DownValues[f], ! FreeQ[First[#], Pattern] &]);

(* phases enter t_G(r) near its logarithmic singularity: keep them exact or at 30 digits *)
exactish[x_] := If[ExactNumberQ[x], x, SetPrecision[x, 30]];


(* ::Section:: *)
(*Separatrix orbit*)


(* ::Subsection:: *)
(*Unstable circular orbit*)


EnergyS[rs_] := ((rs - 2) Sqrt[rs] + $Spin)/Sqrt[(rs - 3) rs^2 + 2 $Spin rs^(3/2)];
MomentumS[rs_] := (rs^2 - 2 $Spin Sqrt[rs] + $Spin^2)/Sqrt[(rs - 3) rs^2 + 2 $Spin rs^(3/2)];
OmegaS[rs_] := 1/(rs^(3/2) + $Spin);
GammaS[rs_] := Sqrt[(rs - 3 + 2 $Spin/Sqrt[rs])/(rs (6 - rs) - 8 $Spin Sqrt[rs] + 3 $Spin^2)];
EccS[rs_] := (-rs^2 + 6 rs - 8 $Spin Sqrt[rs] + 3 $Spin^2)/(rs^2 - 2 rs + $Spin^2);
SemiLatusS[rs_] := (4 rs (Sqrt[rs] - $Spin)^2)/(rs^2 - 2 rs + $Spin^2);
(* e-folding rate in t: (1/Gamma_star) dlambda/dt at r_star (Schwarzschild) *)
KappaS[rs_] := (rs - 2)/(EnergyS[rs] rs^3 GammaS[rs]);

SeparatrixRadius[e_] := (6 + 2 e)/(1 + e);
SeparatrixEccentricity[rs_] := EccS[rs];

(* the orbit argument is e (0 < e < 1) or r_star (4 < r_star < 6) *)
OrbitRadius[x_?NumericQ] := If[x >= 1, x, SeparatrixRadius[x]];
OrbitEccentricity[x_?NumericQ] := If[x >= 1, EccS[x], x];
validOrbitQ[x_?NumericQ] := (0 < x < 1 || 4 < x < 6) ||
   (Message[EccentricMergerRingdown::badorbit, x]; False);
validOrbitQ[x_] := (Message[EccentricMergerRingdown::badorbit, x]; False);
validPhaseQ[psi_?NumericQ] := Mod[psi, 2 Pi] != 0 || (Message[EccentricMergerRingdown::badphase, psi]; False);

SeparatrixData[orbit_?NumericQ] := Module[{rs = OrbitRadius[orbit]},
  <|"Radius" -> rs, "Eccentricity" -> EccS[rs], "SemiLatusRectum" -> SemiLatusS[rs],
    "Energy" -> EnergyS[rs], "AngularMomentum" -> MomentumS[rs],
    "Frequency" -> OmegaS[rs], "Period" -> 2 Pi/OmegaS[rs],
    "Lyapunov" -> GammaS[rs], "LyapunovExponent" -> KappaS[rs],
    "Apoapsis" -> Apoapsis[rs]|>];


(* ::Subsection:: *)
(*Homoclinic orbit and critical plunge in Mino time*)


RadiusAtPhase[rs_, psi_] := SemiLatusS[rs]/(1 + EccS[rs] Cos[psi]);
Apoapsis[rs_] := RadiusAtPhase[rs, Pi];
(* sr = +1 on the outgoing leg of the final approach, -1 on the ingoing one *)
RadialBranch[psi_] := If[Mod[psi, 2 Pi] < Pi, 1, -1];

fSchw[r_] := 1 - 2/r;
Potential[r_, EE_, LL_] :=
  fSchw[r] + ($Spin^2 (1 - EE^2) + LL^2)/r^2 - (2 (LL - $Spin EE)^2)/r^3;

(* dt/dlambda, with Mino time d tau = r^2 d lambda *)
dtdlambda[rs_] := With[{E0 = N@EnergyS[rs]}, Function[r, E0 r^3/(r - 2)]];

(* Mino time of apoapsis, written without the rp - rs cancellation at small psi *)
LambdaApoapsisRs[rs_, psirs_] :=
  GammaS[rs] Sign[Sin[psirs]] ArcCosh[(3 + Cos[psirs])/(2 Sin[psirs/2]^2)];

LambdaApoapsis[orbit_?NumericQ, psirs_?NumericQ] := LambdaApoapsisRs[OrbitRadius[orbit], psirs];

(* homoclinic orbit centred on lambda_a: r_a at lambda_a, r -> r_star for lambda -> +Infinity *)
HomoclinicRadius[rs_, la_] := With[{r0 = N[rs], c = N[SemiLatusS[rs]/(4 rs EccS[rs])],
    G = N[GammaS[rs]], l0 = N[la]},
  Function[lam, r0 - r0/(1 - c (1 + Cosh[(lam - l0)/G]))]];

(* critical plunge centred on lambda_c: r -> r_star for lambda -> -Infinity *)
PlungeRadius[rs_, lc_] := With[{r0 = N[rs], c = N[SemiLatusS[rs]/(4 rs EccS[rs])],
    G = N[GammaS[rs]], l0 = N[lc]},
  Function[lam, r0 - r0/(1 - c (1 - Cosh[(lam - l0)/G]))]];

(* Mino time from the plunge centre back to r < r_star (r = r_H gives Delta lambda_H) *)
PlungeLambdaOffset[rs_, r_] :=
  GammaS[rs] ArcCosh[1 + 4 EccS[rs] rs r/(SemiLatusS[rs] (rs - r))];

(* Mino time from apoapsis to r > r_star on the homoclinic orbit *)
HomoclinicLambdaOffset[rs_, r_] :=
  GammaS[rs] ArcCosh[(4 r rs EccS[rs] - r SemiLatusS[rs] + rs SemiLatusS[rs])/((r - rs) SemiLatusS[rs])];

(* lambda_# (Paper I), with v = vhat_# = v_#/Sqrt[epsilon]: matched crossing of r_star *)
lambdaSharpRs[rs_, la_, eps_, v_] :=
  la + GammaS[rs]/2 Abs[Log[eps]] +
   GammaS[rs] Log[16 EccS[rs] rs^2/(SemiLatusS[rs] GammaS[rs] Abs[v])];

(* lambda_LR^G - lambda_ap = Gamma_star (-Log[eps] + beta_star), Paper II, Eqs. (100)-(101), i.e.
   2 (lambda_# - lambda_ap) - PlungeLambdaOffset[rs, 3] with lambda_c = 2 lambda_# - lambda_ap. *)
betaStar[rs_, v_] :=
  2 Log[16 EccS[rs] rs^2/(SemiLatusS[rs] GammaS[rs] Abs[v])] -
   ArcCosh[1 + 12 EccS[rs] rs/(SemiLatusS[rs] (rs - 3))];

lightRingDelayRs[rs_, eps_, v_] := GammaS[rs] (-Log[eps] + betaStar[rs, v]);

LightRingDelay[orbit_?NumericQ, eps_?NumericQ, v_?NumericQ] /; validOrbitQ[orbit] :=
  N@lightRingDelayRs[OrbitRadius[orbit], eps, v];


(* ::Section:: *)
(*Flux tables*)


(* ::Subsection:: *)
(*Reading*)


SetFluxDirectories[dirs_List] := (
  $FluxDirectories = dirs;
  clearMemo /@ {FluxGroups, FluxOfRadius, deltaSharpMemo};
  dirs);

FluxFile[quantity_, part_] := Module[{name, hits},
  name = StringJoin["flux_data_", quantity, "_homoclinic_",
    If[part === "In", "infinity", "horizon"], "_tortoise.csv"];
  hits = Select[FileNameJoin[{#, name}] & /@ $FluxDirectories, FileExistsQ];
  If[hits === {}, $Failed, First[hits]]];

(* es stays exact, to match the keys of the file (1/10, not 0.1) *)
num[v_String] := ToExpression[v];
num[v_] := v;

FluxGroups[quantity_, part_] := FluxGroups[quantity, part] =
 Module[{file, rows},
  file = FluxFile[quantity, part];
  If[file === $Failed, Return[$Failed]];
  rows = {num[#[[1]]], N[num[#[[2]]]], Round[num[#[[3]]]], N[num[#[[4]]]]} & /@
    Rest[Import[file, "CSV"]];
  GroupBy[rows, {#[[1]], #[[3]]} &, SortBy[{#[[2]], #[[4]]} & /@ #, First] &]];

(* tabulated eccentricity matching e (an inexact e is matched within 10^-8) *)
fluxKey[g_, e_, sr_] := SelectFirst[Keys[g], #[[2]] == sr && Abs[#[[1]] - e] < 10^-8 &, $Failed];


(* ::Subsection:: *)
(*Fluxes as functions of radius*)


TortoiseToRadius[x_] := 2 (1 + ProductLog[Sqrt[Exp[-2 + x]]]);

FluxOfRadius[quantity_, part_, e_, sr_] := FluxOfRadius[quantity, part, e, sr] =
 Module[{g = FluxGroups[quantity, part], key},
  If[g === $Failed, Return[$Failed]];
  key = fluxKey[g, e, sr];
  If[key === $Failed, Return[$Failed]];
  Interpolation[SortBy[{TortoiseToRadius[#[[1]]], #[[2]]} & /@ g[key], First]]];

TotalFlux[quantity_String, orbit_?NumericQ, sr_] :=
 Module[{e = OrbitEccentricity[orbit], fi, fu},
  fi = FluxOfRadius[quantity, "In", e, sr];
  fu = FluxOfRadius[quantity, "Up", e, sr];
  If[fi === $Failed || fu === $Failed, Return[$Failed]];
  Function[r, fi[r] + fu[r]]];

FluxRadialRange[orbit_?NumericQ] := Module[{e = OrbitEccentricity[orbit], fs, doms},
  fs = Flatten[Table[FluxOfRadius[q, p, e, sr],
     {q, {"energy", "momentum"}}, {p, {"In", "Up"}}, {sr, {1, -1}}]];
  If[MemberQ[fs, $Failed], Return[$Failed]];
  doms = First[#["Domain"]] & /@ fs;
  {Max[First /@ doms], Min[Last /@ doms]}];

AvailableFluxEccentricities[] := Module[{g = FluxGroups["energy", "In"], h},
  h = FluxGroups["energy", "Up"];
  If[g === $Failed || h === $Failed, {},
   Sort[Intersection[First /@ Keys[g], First /@ Keys[h]]]]];


(* ::Section:: *)
(*DeltaSharp and transition velocity*)


(* ::Text:: *)
(*Delta_# = excess of E - Omega_star L gained along the final approach, from lambda = 0 (or from the lowest tabulated radius, if the orbit starts below it) down to the lowest tabulated radius (the integrand vanishes at r_star). It does not depend on epsilon and is memoised.*)
(*For psirs -> 0+ it tends to Delta_#(0+) of Paper II, Table III (Method -> "Table"); with the tables of Fluxes/, Method -> "Mino" at psirs = Sqrt[10^-5] or 10^-50 reproduces Table III to its four digits.*)


Options[DeltaSharp] = {"Method" -> "Mino"};

DeltaSharp::badmethod = "\"Method\" -> `1` is not \"Mino\", \"Radius\" or \"Table\".";
DeltaSharp::trange = "Eccentricity `1` is outside the range [1/10, 9/10] of Paper II, Table III.";

(* Paper II, Table III: {e_star, Delta_#(0+)} *)
$DeltaSharpTableIII = {{1/10, 0.05364}, {2/10, 0.06540}, {3/10, 0.07128}, {4/10, 0.07556},
   {5/10, 0.07987}, {6/10, 0.08497}, {7/10, 0.09129}, {8/10, 0.09892}, {9/10, 0.1086}};

DeltaSharpTableIII[rs_] := Module[{e = N@EccS[rs]},
  If[! (1/10 - 10^-8 <= e <= 9/10 + 10^-8), Message[DeltaSharp::trange, e]; Return[$Failed]];
  Interpolation[N[$DeltaSharpTableIII], InterpolationOrder -> 3][e]];
DeltaSharp::nodata = "No flux tables for eccentricity `1`.";
TransitionVelocity::neg = "DeltaSharp = `1` is not positive: no transition velocity.";


(* ::Subsection:: *)
(*Integration over the radius*)


(* E_*^2 - V(r) = (1 - E_*^2) (r - r_star)^2 (r_a - r)/r^3 (Schwarzschild): factored, since the
   difference loses all its digits near the double root; the factored form also stays non-negative.*)
RadialDenominator[rs_] := If[$Spin == 0,
  With[{c = N[1 - EnergyS[rs]^2], r0 = N[rs], ra = N@Apoapsis[rs]},
   Function[r, c (r - r0)^2 (ra - r)/r^3]],
  With[{E0 = EnergyS[rs], L0 = MomentumS[rs]}, Function[r, E0^2 - Potential[r, E0, L0]]]];

IntegrandRadius[rs_, sr_] :=
 Module[{e = EccS[rs], E0 = EnergyS[rs], Om = OmegaS[rs], FE, FL, den},
  FE = TotalFlux["energy", e, sr]; FL = TotalFlux["momentum", e, sr];
  If[FE === $Failed || FL === $Failed, Return[$Failed]];
  den = RadialDenominator[rs];
  Function[r, (-FE[r] + Om FL[r]) (E0/fSchw[r]) (1/Sqrt[den[r]])]];

(* r = r_a - s^2 removes the turning-point singularity. Outgoing start (sr = +1):
   r_ini -> r_a -> r_*; ingoing start (sr = -1): r_ini -> r_*. *)
DeltaSharpRadius[orbit_?NumericQ, psirs_?NumericQ] :=
 Module[{rs = OrbitRadius[orbit], e, ra, dom, rIni, sMin, sIni, sEnd, leg, out, in},
  e = EccS[rs]; ra = N@Apoapsis[rs];
  dom = FluxRadialRange[e];
  If[dom === $Failed, Message[DeltaSharp::nodata, e]; Return[$Failed]];
  rIni = Clip[N@RadiusAtPhase[rs, psirs], dom];
  {sMin, sIni, sEnd} = Sqrt[ra - {Min[dom[[2]], ra], rIni, Clip[N[rs], dom]}];
  leg[sr_, {s1_, s2_}] := Module[{g = IntegrandRadius[rs, sr], gn, s},
    If[g === $Failed, Return[$Failed, Module]];
    gn[sv_?NumericQ] := 2 sv g[ra - sv^2];
    NIntegrate[gn[s], {s, s1, s2}, Method -> "GlobalAdaptive", MaxRecursion -> 20]];
  If[RadialBranch[psirs] == 1,
   out = leg[1, {sMin, sIni}]; in = leg[-1, {sMin, sEnd}],
   out = 0; in = leg[-1, {sIni, sEnd}]];
  If[MemberQ[{out, in}, $Failed], $Failed, out + in]];


(* ::Subsection:: *)
(*Integration over Mino time*)


IntegrandMino[rs_, la_] :=
 Module[{e = EccS[rs], Om = N@OmegaS[rs], FEp, FLp, FEm, FLm, r, jac, dom},
  {FEp, FLp, FEm, FLm} = {TotalFlux["energy", e, 1], TotalFlux["momentum", e, 1],
    TotalFlux["energy", e, -1], TotalFlux["momentum", e, -1]};
  If[MemberQ[{FEp, FLp, FEm, FLm}, $Failed], Return[$Failed]];
  r = HomoclinicRadius[rs, la]; jac = dtdlambda[rs]; dom = FluxRadialRange[e];
  Function[lam, With[{rr = Clip[r[lam], dom]},
    jac[rr] If[lam <= la, -FEp[rr] + Om FLp[rr], -FEm[rr] + Om FLm[rr]]]]];

DeltaSharpMino[orbit_?NumericQ, psirs_?NumericQ] :=
 Module[{rs = OrbitRadius[orbit], la, g, gn, off, lamMin, lamMax, lam},
  la = N@LambdaApoapsisRs[rs, psirs];
  g = IntegrandMino[rs, la];
  If[g === $Failed, Message[DeltaSharp::nodata, EccS[rs]]; Return[$Failed]];
  (* both legs stop at the lowest tabulated radius (r_star + 10^-10 in Fluxes/): below it r would
     be clipped to that radius and a constant integrated over the whole whirl *)
  off = N@HomoclinicLambdaOffset[rs, First@FluxRadialRange[EccS[rs]]];
  lamMin = Max[0., la - off];
  lamMax = la + off;
  If[lamMax <= 0, Return[0.]];   (* the start is already below the tables *)
  gn[lv_?NumericQ] := g[lv];
  (* split at apoapsis, where the radial branch changes *)
  NIntegrate[gn[lam], Evaluate@If[la > lamMin, {lam, lamMin, la, lamMax}, {lam, lamMin, lamMax}],
   Method -> "GlobalAdaptive", MaxRecursion -> 20]];


(* ::Subsection:: *)
(*Choice of method, velocity, lambda_#*)


DeltaSharp[orbit_?NumericQ, psirs_?NumericQ, OptionsPattern[]] :=
  deltaSharpMemo[OrbitRadius[orbit], psirs, OptionValue["Method"]];

deltaSharpMemo[rs_, psirs_, method_] := Module[{d},
  d = Switch[method,
    "Mino", DeltaSharpMino[rs, psirs],
    "Radius", DeltaSharpRadius[rs, psirs],
    "Table", DeltaSharpTableIII[rs],
    _, Message[DeltaSharp::badmethod, method]; $Failed];
  If[d =!= $Failed, deltaSharpMemo[rs, psirs, method] = d];
  d];

velocityFromDelta[rs_, d_] :=
  -Sqrt[d (2 rs (rs^2 - 2 rs + $Spin^2))/(OmegaS[rs] Sqrt[rs - 3 + 2 $Spin/Sqrt[rs]])];

Options[TransitionVelocity] = Options[DeltaSharp];

TransitionVelocity[orbit_?NumericQ, psirs_?NumericQ, opts : OptionsPattern[]] :=
 With[{d = DeltaSharp[orbit, psirs, opts]},
  Which[d === $Failed, $Failed,
   ! TrueQ[Positive[d]], Message[TransitionVelocity::neg, d]; $Failed,
   True, N@velocityFromDelta[OrbitRadius[orbit], d]]];

Options[LambdaSharp] = Options[DeltaSharp];

LambdaSharp[orbit_?NumericQ, psirs_?NumericQ, eps_?NumericQ, opts : OptionsPattern[]] :=
 Module[{rs = OrbitRadius[orbit], v},
  v = TransitionVelocity[rs, psirs, opts];
  If[v === $Failed, $Failed, N@lambdaSharpRs[rs, LambdaApoapsisRs[rs, psirs], eps, v]]];


(* ::Section:: *)
(*Trajectory*)


(* ::Subsection:: *)
(*Options, messages, key checks*)


Options[MergerTrajectory] = Join[Options[DeltaSharp],
  {"HorizonOffset" -> 10^(-15), "MaxTime" -> 10^9, "Refine" -> 2}];

MergerTrajectory::nostop =
  "lambda came no closer to lambda_H than `1` before t = `2`; \"TimeMax\" is that bound \
rather than the horizon cutoff. Raise \"MaxTime\".";
MergerTrajectory::absent = "`1`: the Association passed in has no key(s) `2`.";
MergerTrajectory::notassoc = "`1`: expected an Association, got `2`.";

(* a missing key returns Missing[] silently, so Associations are checked on entry *)
requireKeys[a_Association, keys_List, caller_String] :=
 Module[{absent = Select[keys, ! KeyExistsQ[a, #] &]},
  absent === {} || (Message[MergerTrajectory::absent, caller, absent]; False)];
requireKeys[a_, keys_List, caller_String] :=
  (Message[MergerTrajectory::notassoc, caller, Short[a]]; False);

(* keys of a trajectory used by the waveform *)
$trajectoryKeys = {"SeparatrixRadius", "Eccentricity", "Phase", "MassRatio", "TransitionVelocity",
   "LambdaApoapsis", "LambdaLightRingGeodesic", "Markers", "TimeLightRing",
   "TimeOfLambda", "TimeOfExtendedLambda", "ExtendedLambdaOfTime"};


(* ::Subsection:: *)
(*Inverse map t(lambda)*)


(* t is nearly linear in -Log[lambda_H - lambda] up to the horizon: interpolate t against it,
   then two Newton steps on lambda(t). *)
inverseTime[sol_, lamH_, tStop_, refine_] := Module[{grid, pairs, last = -Infinity, kept, tu, uMin, uMax, lamCap},
  grid = Flatten[sol["Grid"]];
  Do[grid = Union[grid, Mean /@ Partition[grid, 2, 1]], {refine}];
  (* skip the last points, where lambda_H - lambda rounds to <= 0 *)
  grid = Select[grid, lamH - sol[#] > 0 &];
  pairs = SortBy[{-Log[lamH - sol[#]], #} & /@ grid, First];
  kept = Select[pairs, If[#[[1]] - last > 10^(-12), last = #[[1]]; True, False] &];
  tu = Interpolation[kept];
  {uMin, uMax} = First[tu["Domain"]];
  lamCap = sol[Last[kept][[2]]];
  numericFunction[Function[l,
    Module[{target = Min[l, lamCap], t0},
     t0 = tu[Clip[-Log[lamH - target], {uMin, uMax}]];
     Do[t0 = Clip[t0 + (target - sol[t0])/sol'[t0], {0, tStop}], {2}];
     t0]]]];


(* ::Subsection:: *)
(*MergerTrajectory*)


MergerTrajectory[orbit_?NumericQ, psirs_?NumericQ, eps_?NumericQ, opts : OptionsPattern[]] /;
   validOrbitQ[orbit] && validPhaseQ[psirs] :=
 Module[{rs, e, E0, L0, G, ra, rH, la, dEL, vs, lamS, lamC, dlamH, lamH, lamLRG,
   rFA, rPL, rTR, rOfLam, dlamdt, offset, lam, t, x, eqs, sol, events, tStop,
   lamStop, tOfLam, rOfT, lamLR, tLR, rateLR, tApo, tSharp, epochs, markers},
  rs = OrbitRadius[orbit]; 
  e = EccS[rs];
  {E0, L0, G} = N[{EnergyS[rs], MomentumS[rs], GammaS[rs]}];
  ra = N@Apoapsis[rs]; 
  rH = 1 + Sqrt[1 - $Spin^2];

  dEL = DeltaSharp[rs, psirs, Sequence @@ FilterRules[{opts}, Options[DeltaSharp]]];
  If[dEL === $Failed, Return[$Failed]];
  If[! TrueQ[Positive[dEL]], Message[TransitionVelocity::neg, dEL]; Return[$Failed]];
  vs = N@velocityFromDelta[rs, dEL];

  (* Mino-time landmarks; lambda_c = 2 lambda_# - lambda_a is the centre of the plunge *)
  la = N@LambdaApoapsisRs[rs, psirs];
  lamS = N@lambdaSharpRs[rs, la, eps, vs];
  lamC = 2 lamS - la;
  dlamH = N@PlungeLambdaOffset[rs, rH];
  lamH = lamC - dlamH;
  lamLRG = la + N@lightRingDelayRs[rs, eps, vs];   (* light ring of the reference plunge, Eq. (100) *)

  rFA = HomoclinicRadius[rs, la];
  rPL = PlungeRadius[rs, lamC];
  rTR = With[{r0 = N[rs], a = Sqrt[eps] vs G, l0 = lamS, g = G}, Function[l, r0 + a Sinh[(l - l0)/g]]];
  epochs = <|
    "FinalApproach" -> <|"Trajectory" -> rFA, "LambdaApoapsis" -> la|>,
    "Transition" -> <|"Trajectory" -> rTR, "Velocity" -> vs, "LambdaSharp" -> lamS|>,
    "Plunge" -> <|"Trajectory" -> rPL, "LambdaCenter" -> lamC, "LambdaH" -> lamH|>|>;

  (* composite radius r_FA + r_PL - r_star, rescaled so that r(0) = r_p(psirs) and
     r(lambda_H) = r_H (Paper I) *)
  rOfLam = With[{f = rFA, g = rPL, r0 = N[rs], lmax = lamH, rHor = rH,
      rps = (6 + 2 e)/(1 + e Cos[psirs])},
    numericFunction[Function[l, With[{lc = Clip[l, {0., lmax}]},
       rHor + (rps - rHor)/((f[0] + g[0] - r0) - rHor) ((f[lc] + g[lc] - r0) - rHor)]]]];


  (* integrate lambda(t), regular at the horizon (reached at t = Infinity, hence the cutoff) *)
  offset = N@OptionValue["HorizonOffset"];
  dlamdt[l_?NumericQ] := With[{rr = rOfLam[l]}, (rr - 2)/(E0 rr^3)];
  eqs = {lam'[t] == dlamdt[lam[t]], lam[0] == 0,
    WhenEvent[lam[t] == lamS, Sow[t, "Sharp"]],
    WhenEvent[lam[t] >= lamH - offset, "StopIntegration"]};
  If[la > 0, AppendTo[eqs, WhenEvent[lam[t] == la, Sow[t, "Apoapsis"]]]];
  {sol, events} = Reap[
    Quiet[NDSolveValue[eqs, lam, {t, 0, OptionValue["MaxTime"]},
      Method -> {"TimeIntegration" -> "StiffnessSwitching"},
      InterpolationOrder -> All, MaxSteps -> 10^7, AccuracyGoal -> 15, PrecisionGoal -> 15],
     NDSolveValue::evcvmit],
    {"Apoapsis", "Sharp"}];
  tApo = Which[events[[1]] =!= {}, events[[1, 1, 1]], la == 0, 0., True, Missing["NotReached"]];
  tSharp = If[events[[2]] === {}, Missing["NotReached"], events[[2, 1, 1]]];

  tStop = sol["Domain"][[1, 2]];
  lamStop = sol[tStop];
  (* lambda_H is resolved only to the spacing of machine numbers around it (~10^-13) *)
  If[lamH - lamStop > Max[10 offset, 10 $MachineEpsilon Abs[lamH]],
   Message[MergerTrajectory::nostop, ScientificForm[lamH - lamStop, 3], tStop]];

  tOfLam = inverseTime[sol, lamH, tStop, OptionValue["Refine"]];
  rOfT = With[{s = sol, f = rOfLam, tm = tStop},
    numericFunction[Function[tt, f[s[Clip[tt, {0., tm}]]]]]];

  (* light ring r = 3 on the composite orbit; past it the extended Mino time is linear in t *)
  lamLR = x /. FindRoot[rOfLam[x] == 3, {x, lamS, lamH}, Method -> "Brent",
     AccuracyGoal -> 13, PrecisionGoal -> 13];
  tLR = tOfLam[lamLR];
  rateLR = sol'[tLR];

  (* "ExtendedLambda": abscissa on the extended Mino axis (differs from "Lambda" past t_LR only) *)
  markers = <|
    "Apoapsis" -> <|"Lambda" -> la, "ExtendedLambda" -> la, "Time" -> tApo, "Radius" -> ra|>,
    "Sharp" -> <|"Lambda" -> lamS, "ExtendedLambda" -> lamS, "Time" -> tSharp, "Radius" -> rOfLam[lamS]|>,
    "LightRing" -> <|"Lambda" -> lamLR, "ExtendedLambda" -> lamLR, "Time" -> tLR, "Radius" -> 3.|>,
    "Horizon" -> <|"Lambda" -> lamStop, "ExtendedLambda" -> lamLR + rateLR (tStop - tLR),
      "Time" -> tStop, "Radius" -> rOfLam[lamStop]|>|>;

  <|(* orbit and inputs *)
    "Eccentricity" -> e, "SeparatrixRadius" -> rs, "Phase" -> psirs, "MassRatio" -> eps,
    "Separatrix" -> N@SeparatrixData[rs],
    "InitialRadius" -> N@RadiusAtPhase[rs, psirs], "InitialBranch" -> RadialBranch[psirs],
    (* transition *)
    "DeltaSharp" -> dEL, "TransitionVelocity" -> vs,
    (* Mino-time landmarks *)
    "LambdaApoapsis" -> la, "LambdaSharp" -> lamS, "LambdaLightRing" -> lamLR,
    "LambdaLightRingGeodesic" -> lamLRG, "LambdaH" -> lamH, "DeltaLambdaH" -> dlamH,
    "LambdaPlungeCenter" -> lamC, "LambdaMax" -> lamStop,
    (* coordinate-time landmarks *)
    "TimeApoapsis" -> tApo, "TimeSharp" -> tSharp, "TimeLightRing" -> tLR, "TimeMax" -> tStop,
    "Markers" -> markers,
    (* functions of lambda *)
    "Epochs" -> epochs, "RadiusOfLambda" -> rOfLam, "TimeOfLambda" -> tOfLam,
    "AzimuthOfLambda" -> With[{c = L0}, numericFunction[Function[l, c l]]],
    (* functions of t *)
    "LambdaOfTime" -> sol, "RadiusOfTime" -> rOfT,
    "AzimuthOfTime" -> With[{c = L0, s = sol, tm = tStop},
      numericFunction[Function[tt, c s[Clip[tt, {0., tm}]]]]],
    "OrbitalFrequencyOfTime" -> With[{f = rOfT, c = L0/E0},
      numericFunction[Function[tt, With[{rr = f[tt]}, c (rr - 2)/rr^3]]]],
    (* extended Mino time: lambda up to the light ring, then linear in t *)
    "LambdaRateLightRing" -> rateLR,
    "ExtendedLambdaOfTime" -> With[{s = sol, tm = tStop, t1 = tLR, l1 = lamLR, k = rateLR},
      numericFunction[Function[tt, If[tt <= t1, s[Clip[tt, {0., tm}]], l1 + k (tt - t1)]]]],
    "TimeOfExtendedLambda" -> With[{f = tOfLam, t1 = tLR, l1 = lamLR, k = rateLR},
      numericFunction[Function[l, If[l <= l1, f[l], t1 + (l - l1)/k]]]]|>];


(* ::Subsection:: *)
(*Markers and parameters*)


$markerLabels = <|
  "Apoapsis" -> <|"Lambda" -> "\\lambda_{a}", "Time" -> "u_{a}"|>,
  "Sharp" -> <|"Lambda" -> "\\lambda_{\\#}", "Time" -> "u_{\\#}"|>,
  "LightRing" -> <|"Lambda" -> "\\lambda_{\\mathrm{LR}}", "Time" -> "u_{\\mathrm{LR}}"|>,
  "Horizon" -> <|"Lambda" -> "\\lambda_{\\max}", "Time" -> "u_{\\max}"|>|>;
(* the extended Mino axis uses the lambda labels *)
$markerLabels = (Append[#, "ExtendedLambda" -> #["Lambda"]] &) /@ $markerLabels;

MergerMarkers::nomarkers = "The Association has no \"Markers\" key.";
MergerMarkers::baddomain = "Domain `1` is not \"Time\", \"Lambda\" or \"ExtendedLambda\".";

Options[MergerMarkers] = {"Labels" -> Automatic};

MergerMarkers[obj_Association, domain_String : "Time",
   names : Except[_Rule | _RuleDelayed] : {"Sharp", "LightRing"}, OptionsPattern[]] :=
 Module[{mk = Lookup[obj, "Markers"], sel, labels},
  If[! AssociationQ[mk], Message[MergerMarkers::nomarkers]; Return[{}]];
  If[! MemberQ[{"Time", "Lambda", "ExtendedLambda"}, domain],
   Message[MergerMarkers::baddomain, domain]; Return[{}]];
  sel = Which[names === All, Keys[mk], names === None, {}, StringQ[names], {names}, True, names];
  labels = Join[#[domain] & /@ $markerLabels,
    Replace[OptionValue["Labels"], Except[_Association] -> <||>]];
  Cases[sel, n_String /; KeyExistsQ[mk, n] && NumericQ[mk[n][domain]] :>
    {mk[n][domain], labels[n]}]];

(* numbers only, nested Associations kept *)
scalarPart[a_Association] := DeleteCases[scalarPart /@ a, Null | <||>];
scalarPart[x_?NumericQ] := x;
scalarPart[x : {__?NumericQ}] := x;
scalarPart[x_Missing] := x;
scalarPart[_] := Null;

MergerParameters[obj_Association] := scalarPart[obj];


(* ::Section:: *)
(*Waveform*)


(* ::Text:: *)
(*Geodesic waveforms (Paper II): h_X(u) = Exp[-I m dphi_X] hbar_X(u - dt_X), X = FA (homoclinic), PL (plunge), translated to the time and azimuth of the inspiral.*)
(*Both tend to the circular mode on r_star, h_star(u) = H_star Exp[-I m (Omega_star u + phi_star)] : the final approach for u -> +Infinity, the plunge for u -> -Infinity.*)
(*Composite: h = h_FA + h_PL - h_star. Everything below is per unit mass ratio; the strain factor is DataReader`StrainFactor.*)


(* ::Subsection:: *)
(*Options and messages*)


Options[MergerWaveform] = Join[
  {"Part" -> "In", "Domain" -> "Time", "LambdaExtension" -> "LightRing",
   "DeltaOmega" -> 1/2000, "NCutHomoclinic" -> 21, "NCutPlunge" -> 12,
   "InitialTime" -> 0, "InitialAzimuth" -> 0, "Trajectory" -> Automatic},
  Options[MergerTrajectory]];

MergerWaveform::nodata = "No waveform data for l=`1`, m=`2`, e=`3`, part=`4`, orbit=`5`.";
MergerWaveform::baddomain = "\"Domain\" -> `1` is not \"Time\" or \"Lambda\".";
MergerWaveform::badext = "\"LambdaExtension\" -> `1` is not \"LightRing\" or None.";
MergerWaveform::m0 = "m = 0 has no circular carrier and is not supported.";
MergerWaveform::mismatch =
  "The \"Trajectory\" passed in was built for {orbit, psirs, epsilon} = `1`, not `2`; it is used as given.";


(* ::Subsection:: *)
(*Circular mode*)


(* Amplitude K_*/W(m Omega_star) of the master function of the circular mode on r_star.
   coeffstar -> {alpha_star, K1, K2, 1/W}; at r_star (rdot = 0) the kernel does not depend on sr.
   psi_{l,-m} = (-1)^m Conjugate[psi_{l,m}]. *)
circularAmplitude[l_, m_, rs_, part_] := Module[{a},
  a = N[Times @@ DataReader`coeffstar[l, Abs[m], rs, part, "plunge"][[{2, 4}]]];
  If[m > 0, a, (-1)^m Conjugate[a]]];

DoubleRootWaveform[l_Integer, m_Integer, orbit_?NumericQ, part_String : "In"] /; m != 0 :=
 Module[{rs = OrbitRadius[orbit], a},
  If[! MemberQ[$Packages, "DataReader`"], Message[EccentricMergerRingdown::noreader]; Return[$Failed]];
  a = circularAmplitude[l, m, rs, part];
  With[{c = a, w = m N@OmegaS[rs]}, numericFunction[Function[u, c Exp[-I w u]]]]];


(* ::Subsection:: *)
(*Alignment of the geodesic waveforms*)


ComputeShifts[traj_Association, tp0_ : 0, phip0_ : 0] :=
 Module[{rs, psi, Om, L0, sr, rp0, dtFA, dphiFA, cFA, cPL, dL, dtPL, dphiPL},
  If[! MemberQ[$Packages, "Geodesics`"], Message[EccentricMergerRingdown::nogeod]; Return[$Failed]];
  rs = exactish[traj["SeparatrixRadius"]];
  psi = exactish[traj["Phase"]];
  Om = OmegaS[rs];
  L0 = MomentumS[rs];
  sr = RadialBranch[psi];
  rp0 = RadiusAtPhase[rs, psi];

  (* the geodesic origins are t_G = phi_G = 0 at apoapsis.
     phi_G(rp0) = -L_star lambda_ap, so dphiFA = phip0 + L_star lambda_ap as well. *)
  {dtFA, dphiFA} = {tp0, phip0} - If[Mod[psi, 2 Pi] == Pi, {0, 0},
     N[{Geodesics`tp[rp0, rs, sr], Geodesics`\[Phi]p[rp0, rs, sr]}, 30]];

  (* clock offsets c = -phi0/Omega_star, phi0 = lim (phi_G - Omega_star t_G) at r_star:
     the future end of the homoclinic orbit (sr = -1) and the past end of the plunge. *)
  cFA = -N[Geodesics`\[Phi]0[rs, -1, "homoclinic"], 30]/Om;
  cPL = -N[Geodesics`\[Phi]0[rs, 1, "plunge"], 30]/Om;

  (* the origin of the plunge waveform sits at the light ring of the
     reference plunge, lambda_LR^G - lambda_ap = Gamma_star (-Log[eps] + beta_star). *)
  dL = lightRingDelayRs[rs, traj["MassRatio"], traj["TransitionVelocity"]];
  dtPL = dtFA + cFA - cPL + L0/Om dL;
  dphiPL = dphiFA + L0 dL;

  N@<|"FinalApproach" -> <|"TimeShift" -> dtFA, "PhaseShift" -> dphiFA, "ClockOffset" -> cFA|>,
    "Plunge" -> <|"TimeShift" -> dtPL, "PhaseShift" -> dphiPL, "ClockOffset" -> cPL|>,
    "PhiStar" -> dphiFA - Om (dtFA + cFA),   (* = dphiPL - Om (dtPL + cPL) *)
    "LightRingDelay" -> dL,
    "InitialTime" -> tp0, "InitialAzimuth" -> phip0|>];


(* ::Subsection:: *)
(*Assembly*)


checkTrajectory[traj_Association, orbit_, psirs_, eps_] := With[
  {have = Lookup[traj, {"SeparatrixRadius", "Phase", "MassRatio"}],
   want = {OrbitRadius[orbit], psirs, eps}},
  If[! (VectorQ[have, NumericQ] && Max[Abs[N[have - want]]/(1 + Abs[N[want]])] < 10^-10),
   Message[MergerWaveform::mismatch, have, want]]];
checkTrajectory[___] := Null;

dataWindow[args__] := With[{info = Quiet@DataReader`TimeWindowInfo[args]},
  If[AssociationQ[info], N@info["Domain"], {-Infinity, Infinity}]];

MergerWaveformParts[l_Integer, m_Integer, orbit_?NumericQ, psirs_?NumericQ, eps_?NumericQ,
   opts : OptionsPattern[MergerWaveform]] :=
 Module[{traj, part, dw, nnH, nnP, t0, rs, e, Om, psiH, psiP, sh, A, c, H, dtFA, dphiFA, dtPL,
   dphiPL, phiS, fa, pl, uco, comp, winFA, winPL, tLR, tEnd, mk},
  If[m == 0, Message[MergerWaveform::m0]; Return[$Failed]];
  If[! MemberQ[$Packages, "DataReader`"], Message[EccentricMergerRingdown::noreader]; Return[$Failed]];
  traj = OptionValue["Trajectory"];
  If[traj === Automatic,
   traj = MergerTrajectory[orbit, psirs, eps,
     Sequence @@ FilterRules[{opts}, Options[MergerTrajectory]]],
   checkTrajectory[traj, orbit, psirs, eps]];
  If[traj === $Failed || ! requireKeys[traj, $trajectoryKeys, "MergerWaveformParts"], Return[$Failed]];

  rs = traj["SeparatrixRadius"]; 
  e = traj["Eccentricity"]; 
  Om = N@OmegaS[rs];
  {part, dw, nnH, nnP, t0} =
   OptionValue[{"Part", "DeltaOmega", "NCutHomoclinic", "NCutPlunge", "InitialTime"}];

  psiH = DataReader`\[Psi][l, m, e, part, "homoclinic", dw, nnH];
  psiP = DataReader`\[Psi][l, m, e, part, "plunge", dw, nnP];
  If[Head[psiH] =!= Function || Head[psiP] =!= Function,
   Message[MergerWaveform::nodata, l, m, e, part, "homoclinic/plunge"]; Return[$Failed]];

  sh = ComputeShifts[traj, t0, OptionValue["InitialAzimuth"]];
  If[sh === $Failed, Return[$Failed]];
  {dtFA, dphiFA} = Lookup[sh["FinalApproach"], {"TimeShift", "PhaseShift"}];
  {dtPL, dphiPL} = Lookup[sh["Plunge"], {"TimeShift", "PhaseShift"}];
  phiS = sh["PhiStar"];

  (* strain factor (sign of the odd sector set by the boundary) and H_star *)
  c = DataReader`StrainFactor[l, m, part];
  A = circularAmplitude[l, m, rs, part];
  H = c A;

  fa = With[{f = psiH, dt = dtFA, k = c Exp[-I m dphiFA]}, numericFunction[Function[u, k f[u - dt]]]];
  pl = With[{f = psiP, dt = dtPL, k = c Exp[-I m dphiPL]}, numericFunction[Function[u, k f[u - dt]]]];
 
  uco = With[{k = H Exp[-I m phiS], w = m Om}, numericFunction[Function[u, k Exp[-I w u]]]];

  comp = With[{f = fa, g = pl, h = uco}, numericFunction[Function[u, f[u] + g[u] - h[u]]]];

  winFA = dataWindow[l, m, e, part, "homoclinic", dw, nnH] + dtFA;
  winPL = dataWindow[l, m, e, part, "plunge", dw, nnP] + dtPL;
  tLR = traj["TimeLightRing"] + t0;
  tEnd = Min[winPL[[2]], tLR + 250];

  (* Markers in u: u_ap = dt_hom, u_LR = dt_pl, u_# = t_p(lambda_#); the horizon
     marker is the end of the integration of the trajectory. *)
  mk = Map[If[NumericQ[#["Time"]], <|#, "Time" -> #["Time"] + t0|>, #] &, traj["Markers"]];
  mk["Apoapsis"] = <|mk["Apoapsis"], "Time" -> dtFA|>;
  mk["LightRing"] = <|mk["LightRing"], "Time" -> dtPL|>;

  <|"Mode" -> {l, m}, "Part" -> part, "Trajectory" -> traj,
    (* pieces h/epsilon, functions of u *)
    "FinalApproach" -> fa, "Plunge" -> pl, "UCO" -> uco, "Composite" -> comp,
    (* untranslated geodesic strains hbar_X(u)/epsilon *)
    "FinalApproachRaw" -> With[{f = psiH, k = c}, numericFunction[Function[u, k f[u]]]],
    "PlungeRaw" -> With[{f = psiP, k = c}, numericFunction[Function[u, k f[u]]]],
    (* circular mode and alignment *)
    "Frequency" -> m Om, "CircularAmplitude" -> H,
    "Shifts" -> sh, "Dephasings" -> {{dtFA, dphiFA}, {dtPL, dphiPL}, phiS},
    (* |h_X - h_star|/|H_star| where h_X should be circular: early plunge, late final approach *)
    "AlignmentCheck" -> <|"PlungeAtStart" -> Abs[pl[N@t0] - uco[N@t0]]/Abs[H],
      "FinalApproachAtLightRing" -> Abs[fa[tLR] - uco[tLR]]/Abs[H]|>,
    (* times *)
    "DataWindows" -> <|"FinalApproach" -> winFA, "Plunge" -> winPL|>,
    "Markers" -> mk, "TimeStart" -> N@t0, "TimeEnd" -> tEnd, "TimeDataEnd" -> winPL[[2]],
    "LambdaLightRing" -> traj["LambdaLightRing"],
    "LambdaEnd" -> traj["ExtendedLambdaOfTime"][tEnd - t0]|>];

MergerWaveform[l_Integer, m_Integer, orbit_?NumericQ, psirs_?NumericQ, eps_?NumericQ,
   opts : OptionsPattern[]] :=
 Module[{p, tOfLam},
  p = MergerWaveformParts[l, m, orbit, psirs, eps, opts];
  If[p === $Failed, Return[$Failed]];
  Switch[OptionValue["Domain"],
   "Time", p["Composite"],
   (* Mino time stops at lambda_max; the extended one runs through the ringdown *)
   "Lambda",
   tOfLam = Switch[OptionValue["LambdaExtension"],
     "LightRing", p["Trajectory"]["TimeOfExtendedLambda"],
     None, p["Trajectory"]["TimeOfLambda"],
     _, Message[MergerWaveform::badext, OptionValue["LambdaExtension"]]; Return[$Failed]];
   With[{w = p["Composite"], g = tOfLam, t0 = N@OptionValue["InitialTime"]},
    numericFunction[Function[lam, w[g[lam] + t0]]]],
   _, Message[MergerWaveform::baddomain, OptionValue["Domain"]]; $Failed]];


(* ::Chapter:: *)
(*End package*)


End[]
EndPackage[]
