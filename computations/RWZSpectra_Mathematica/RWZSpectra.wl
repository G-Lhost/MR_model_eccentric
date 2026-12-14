(* ::Package:: *)

(* :Title: RWZSpectra *)
(* :Context: RWZSpectra` *)
(* :Summary:
     Entry point of the Main project. Computes the Fourier amplitudes alpha_lm(omega) and the
     spectra C_lm(omega) = i alpha_lm(omega)/(omega - m Omega_star) of the Regge-Wheeler-Zerilli
     master functions sourced by a particle on a separatrix geodesic of Schwarzschild (Paper II):
       orbit = "homoclinic"   homoclinic orbit, radiation "In" (infinity) or "Up" (horizon);
       orbit = "plunge"       critical plunge, radiation "In" only.
     The eccentricity e fixes the unstable circular orbit r_star = (6+2e)/(1+e) and its frequency
     Omega_star = r_star^(-3/2). Units G = c = M = 1. Give e and omega as exact numbers.
   :Usage:
     Get["/path/to/Main/RWZSpectra.wl"]
     RWZAlpha["homoclinic", "In", 2, 2, 1/10, 1/4]
     RWZSpectrum["plunge", "In", 2, 2, 1/10, "OmegaRange" -> {1/4, 1/2}]
     RWZSpectraRun["homoclinic", "In", 2, {1/10, 1/4}, "OutputDirectory" -> "results", "Parallel" -> True]
*)

With[{dir = FileNameJoin[{DirectoryName[$InputFileName], "Packages"}]},
  If[! MemberQ[$Path, dir], PrependTo[$Path, dir]]];

BeginPackage["RWZSpectra`", {"InverseWronskian`", "HomoclinicAlpha`", "CriticalPlungeAlpha`", "SpectrumIO`"}];

RWZSeparatrixRadius::usage =
  "RWZSeparatrixRadius[e] gives r_star = (6+2e)/(1+e), the radius of the unstable circular orbit of the \
separatrix geodesic of eccentricity e.";

RWZOmegaStar::usage = "RWZOmegaStar[e] gives Omega_star = r_star^(-3/2).";

RWZAlpha::usage =
  "RWZAlpha[orbit, radiation, l, m, e, omega] gives alpha_lm(omega) for orbit = \"homoclinic\" or \"plunge\" and \
radiation = \"In\" (infinity) or \"Up\" (horizon, homoclinic orbit only), with 1 <= m <= l. \
Options: \"WorkingPrecision\" (30), \"OrderOfMagnitude\" (0: values are never set to 0), \"Timeout\" (300 s per integration).";

RWZAlphaResonant::usage =
  "RWZAlphaResonant[orbit, radiation, l, m, e] gives the closed-form amplitude at the resonant frequency |m| Omega_star.";

RWZFrequencyThresholds::usage =
  "RWZFrequencyThresholds[orbit, radiation, l, m, e] gives {omega_-, omega_+}, the frequencies beyond which \
|alpha(omega)| falls below |alpha_resonant|/10^n, with n = \"OrderOfMagnitudeExponent\". The search uses the method \
of the production runs: linear scan for the homoclinic orbit, bracketing and bisection for the plunge.";

RWZSpectrum::usage =
  "RWZSpectrum[orbit, radiation, l, m, e] gives the spectrum {{omega, C(omega)}, ...}, with omega in increasing order, \
on the grid omega = k \"DeltaOmega\" between the two frequency thresholds (|omega| <= \"OmegaCut\"). \
\"OutputFile\" -> base also writes base.csv in the format of the spectrum files.";

RWZSpectraRun::usage =
  "RWZSpectraRun[orbit, radiation, l, {e1, e2, ...}] computes every mode m = l, ..., 1 for each eccentricity and writes \
one file Modes<radiation><l>e0<Round[10^5 e]><Homo|Critical>.csv per eccentricity in \"OutputDirectory\". \
Progress is saved after each chunk of \"ChunkSize\" frequencies, so an interrupted run resumes where it stopped. \
Returns the list of files written.";

RWZSpectra::badorbit = "orbit must be \"homoclinic\" or \"plunge\", and radiation \"In\" or \"Up\".";
RWZSpectra::noup = "The Up amplitude is not computed for the critical plunge.";
RWZSpectra::badmode = "The mode must satisfy l >= 2 and 1 <= m <= l.";
RWZSpectra::noband =
  "l=`1` m=`2` e=`3`: no frequency below OmegaCut where |alpha| falls under the threshold, so the whole grid is \
computed. If |alpha| levels off at large |omega|, the working precision is too low (40 digits are needed at e = 7/10).";

Begin["`Private`"];

$packagesDirectory = FileNameJoin[{DirectoryName[$InputFileName], "Packages"}];


(* ::Section:: *)
(*Orbit parameters and defaults*)


RWZSeparatrixRadius[e_] := (6 + 2 e)/(1 + e);
RWZOmegaStar[e_] := RWZSeparatrixRadius[e]^(-3/2);

(* Production settings of Paper II *)
defaultOmegaCut["homoclinic"] = 3;
defaultOmegaCut["plunge"] = 4;
defaultExponent["homoclinic"] = 21;
defaultExponent["plunge"] = 12;
defaultRestart["homoclinic", "In"] = 10;
defaultRestart["homoclinic", "Up"] = 3;
defaultRestart["plunge", "In"] = 5;

alphaFunction["homoclinic", "In"] = HomoclinicAlphaIn;
alphaFunction["homoclinic", "Up"] = HomoclinicAlphaUp;
alphaFunction["plunge", "In"] = CriticalPlungeAlphaIn;

validQ[orbit_, radiation_, l_, m_] := Which[
   ! MemberQ[{"homoclinic", "plunge"}, orbit] || ! MemberQ[{"In", "Up"}, radiation],
   Message[RWZSpectra::badorbit]; False,
   orbit === "plunge" && radiation === "Up", Message[RWZSpectra::noup]; False,
   ! (IntegerQ[l] && IntegerQ[m] && l >= 2 && 1 <= m <= l), Message[RWZSpectra::badmode]; False,
   True, True];

SetAttributes[withTimeout, HoldRest];
withTimeout[t_, expr_] := Block[{$HomoclinicTimeout = t, $CriticalPlungeTimeout = t}, expr];


(* ::Section:: *)
(*Single amplitudes*)


Options[RWZAlpha] = {"WorkingPrecision" -> 30, "OrderOfMagnitude" -> 0, "Timeout" -> 300};

RWZAlpha[orbit_String, radiation_String, l_, m_, e_, omega_, OptionsPattern[]] := Module[{invW},
   If[! validQ[orbit, radiation, l, m], Return[$Failed]];
   invW = OneOver2iwAinDataFunction[l];
   If[invW === $Failed, Return[$Failed]];
   withTimeout[OptionValue["Timeout"],
    alphaFunction[orbit, radiation][l, m, RWZSeparatrixRadius[e], omega, OptionValue["WorkingPrecision"], invW,
     OptionValue["OrderOfMagnitude"], Infinity]]];

RWZAlphaResonant[orbit_String, radiation_String, l_, m_, e_] := (
   If[! validQ[orbit, radiation, l, m], Return[$Failed]];
   Switch[orbit,
    "homoclinic", HomoclinicAlphaResonant[l, m, RWZSeparatrixRadius[e], radiation],
    "plunge", CriticalPlungeAlphaResonant[l, m, RWZSeparatrixRadius[e]]]);


(* ::Section:: *)
(*Frequency band*)


Options[RWZFrequencyThresholds] = {"OmegaCut" -> Automatic, "WorkingPrecision" -> 30,
   "OrderOfMagnitudeExponent" -> Automatic, "Timeout" -> 300};

RWZFrequencyThresholds[orbit_String, radiation_String, l_, m_, e_, opts : OptionsPattern[]] := Module[{invW, ord},
   If[! validQ[orbit, radiation, l, m], Return[$Failed]];
   invW = OneOver2iwAinDataFunction[l];
   If[invW === $Failed, Return[$Failed]];
   ord = Abs[RWZAlphaResonant[orbit, radiation, l, m, e]]/
     10^Replace[OptionValue["OrderOfMagnitudeExponent"], Automatic :> defaultExponent[orbit]];
   withTimeout[OptionValue["Timeout"],
    thresholds[orbit, radiation, l, m, RWZSeparatrixRadius[e], ord,
     Replace[OptionValue["OmegaCut"], Automatic :> defaultOmegaCut[orbit]], OptionValue["WorkingPrecision"], invW]]];

thresholds["homoclinic", radiation_, l_, m_, rs_, ord_, wcut_, prec_, invW_] :=
  {HomoclinicThreshold[l, m, rs, -1, radiation, ord, wcut, prec, invW],
   HomoclinicThreshold[l, m, rs, 1, radiation, ord, wcut, prec, invW]};

thresholds["plunge", _, l_, m_, rs_, ord_, wcut_, prec_, invW_] :=
  {CriticalPlungeThreshold[l, m, rs, -1, ord, wcut, prec, invW],
   CriticalPlungeThreshold[l, m, rs, 1, ord, wcut, prec, invW]};

(* Two-sided grid of the production runs, then the frequencies between the thresholds in increasing order *)
omegaGrid[wcut_, dw_] := Join[Range[0, wcut, dw], Reverse[Range[-wcut, -dw, dw]]];

activeOmegas[grid_List, {neg_, pos_}] :=
  Join[Reverse[Select[grid, # < 0 && # >= neg &]], Select[grid, # >= 0 && # <= pos &]];


(* ::Section:: *)
(*Spectrum of one mode*)


Options[RWZSpectrum] = {"OmegaCut" -> Automatic, "DeltaOmega" -> 1/2000, "WorkingPrecision" -> 30,
   "OrderOfMagnitudeExponent" -> Automatic, "Thresholds" -> Automatic, "OmegaRange" -> All,
   "Parallel" -> False, "Kernels" -> Automatic, "ChunkSize" -> 100, "KernelRestartEvery" -> Automatic,
   "Timeout" -> 300, "OutputFile" -> None, "Verbose" -> True};

(* Everything a mode needs: radius, inverse Wronskian, truncation, thresholds and frequencies. *)
modeSetup[orbit_, radiation_, l_, m_, e_, opts_List] := Module[{o, rs, invW, wcut, prec, ord, thr, omegas, range},
   o[name_] := OptionValue[RWZSpectrum, opts, name];
   rs = RWZSeparatrixRadius[e];
   invW = OneOver2iwAinDataFunction[l];
   If[invW === $Failed, Return[$Failed]];
   wcut = Replace[o["OmegaCut"], Automatic :> defaultOmegaCut[orbit]];
   prec = o["WorkingPrecision"];
   ord = Abs[RWZAlphaResonant[orbit, radiation, l, m, e]]/
     10^Replace[o["OrderOfMagnitudeExponent"], Automatic :> defaultExponent[orbit]];
   If[o["Verbose"], Print["l=", l, " m=", m, " e=", N[e], ": negligibility threshold ", N[ord]]];
   thr = Replace[o["Thresholds"], Automatic :>
      withTimeout[o["Timeout"], thresholds[orbit, radiation, l, m, rs, ord, wcut, prec, invW]]];
   If[o["Verbose"], Print["l=", l, " m=", m, " e=", N[e], ": frequency band ", N[thr]]];
   If[orbit === "homoclinic" && thr === {-Infinity, Infinity}, Message[RWZSpectra::noband, l, m, e]];
   omegas = activeOmegas[omegaGrid[wcut, o["DeltaOmega"]], thr];
   range = o["OmegaRange"];
   If[MatchQ[range, {_, _}], omegas = Select[omegas, range[[1]] <= # <= range[[2]] &]];
   <|"rs" -> rs, "OmegaStar" -> rs^(-3/2), "InverseWronskian" -> invW, "Precision" -> prec,
    "Thresholds" -> thr, "Omegas" -> omegas,
    (* truncation passed to the amplitude inside the band, as in the production runs *)
    "Cut" -> If[orbit === "plunge", ord/10^100, 0]|>];

(* Parallel kernels: same packages as the master kernel; the inverse Wronskian is shared as sharedInvW. *)
setupKernels[n_, t_] := (
   If[$KernelCount == 0, If[n === Automatic, LaunchKernels[], LaunchKernels[n]]];
   With[{p = $packagesDirectory, tt = t},
    ParallelEvaluate[
     $HistoryLength = 0;
     If[! MemberQ[$Path, p], PrependTo[$Path, p]];
     Needs["HomoclinicAlpha`"]; Needs["CriticalPlungeAlpha`"];
     HomoclinicAlpha`$HomoclinicTimeout = tt; CriticalPlungeAlpha`$CriticalPlungeTimeout = tt;]];
   DistributeDefinitions[sharedInvW];);

restartKernels[t_] := Module[{n = $KernelCount},
   CloseKernels[];
   setupKernels[n, t]];

(* alpha on the active frequencies of one chunk, with the thresholds and truncation of the production runs *)
alphaChunk[fn_, s_Association, l_, m_, ws_List, parallelQ_] :=
  With[{rs = s["rs"], prec = s["Precision"], cut = s["Cut"], neg = s["Thresholds"][[1]], pos = s["Thresholds"][[2]],
    invW = s["InverseWronskian"]},
   If[parallelQ,
    ParallelTable[
     If[w >= 0,
      If[w == 0 || w > pos, 0, fn[l, m, rs, w, prec, sharedInvW, cut, pos]],
      If[w < neg, 0, fn[l, m, rs, w, prec, sharedInvW, cut, Abs[neg]]]],
     {w, ws}, Method -> "FinestGrained"],
    Table[
     If[w >= 0,
      If[w == 0 || w > pos, 0, fn[l, m, rs, w, prec, invW, cut, pos]],
      If[w < neg, 0, fn[l, m, rs, w, prec, invW, cut, Abs[neg]]]],
     {w, ws}]]];

(* Runs one mode chunk by chunk. onSetup[s] receives the mode setup (thresholds included);
   chunkDone[k] tells whether chunk k is already saved; onChunk[k, omegas, Cs] receives each
   computed chunk. Returns the mode setup. *)
runMode[orbit_, radiation_, l_, m_, e_, opts_List, onSetup_, chunkDone_, onChunk_] :=
  Module[{o, s, fn, ws, chunks, alphas, cs, parallelQ, restart, counter = 0},
   o[name_] := OptionValue[RWZSpectrum, opts, name];
   s = modeSetup[orbit, radiation, l, m, e, opts];
   If[s === $Failed, Return[$Failed]];
   onSetup[s];
   fn = alphaFunction[orbit, radiation];
   parallelQ = TrueQ[o["Parallel"]];
   restart = Replace[o["KernelRestartEvery"], Automatic :> defaultRestart[orbit, radiation]];
   If[parallelQ, sharedInvW = s["InverseWronskian"]; setupKernels[o["Kernels"], o["Timeout"]]];
   chunks = Partition[s["Omegas"], UpTo[o["ChunkSize"]]];
   Do[
    If[chunkDone[k],
     If[o["Verbose"], Print["l=", l, " m=", m, " e=", N[e], ": chunk ", k, "/", Length[chunks], " already saved"]],
     If[o["Verbose"], Print["l=", l, " m=", m, " e=", N[e], ": chunk ", k, "/", Length[chunks], " (", Length[chunks[[k]]], " frequencies)"]];
     ws = chunks[[k]];
     alphas = withTimeout[o["Timeout"], alphaChunk[fn, s, l, m, ws, parallelQ]];
     (* C(omega) = I alpha(omega)/(omega - m Omega_star) *)
     cs = I alphas/(ws - m s["OmegaStar"]);
     onChunk[k, ws, cs];
     If[parallelQ,
      ParallelEvaluate[ClearSystemCache[]];
      counter++;
      If[Mod[counter, restart] == 0, restartKernels[o["Timeout"]]]]],
    {k, Length[chunks]}];
   s];

RWZSpectrum[orbit_String, radiation_String, l_, m_, e_, opts : OptionsPattern[]] := Module[{rows = {}, out, s},
   If[! validQ[orbit, radiation, l, m], Return[$Failed]];
   out = OptionValue["OutputFile"];
   If[StringQ[out] && FileExistsQ[out <> ".csv"], DeleteFile[out <> ".csv"]];
   s = runMode[orbit, radiation, l, m, e, Flatten[{opts}], Null &, False &,
     Function[{k, ws, cs},
      rows = Join[rows, Transpose[{ws, cs}]];
      If[StringQ[out], AppendFourierModesChunkCSV[out, e, l, m, ws, cs]]]];
   If[s === $Failed, $Failed, rows]];


(* ::Section:: *)
(*All modes of one l*)


Options[RWZSpectraRun] = Join[
   DeleteCases[Options[RWZSpectrum], ("Thresholds" | "OmegaRange" | "OutputFile") -> _],
   {"OutputDirectory" :> Directory[], "Modes" -> All}];

(* Checkpoint files, next to the output: <base>.done for a finished eccentricity, and for each mode
   <base>_tempmode_m<m>.csv (rows), .done (mode finished), _thresholds.m and _chunk<k>.flag. *)
RWZSpectraRun[orbit_String, radiation_String, l_, eccs_List, opts : OptionsPattern[]] :=
  Module[{dir, modes, files = {}, base, temps, temp, thrFile, thr, s, verbose = OptionValue["Verbose"], modeOpts},
   If[! validQ[orbit, radiation, l, l], Return[$Failed]];
   dir = OptionValue["OutputDirectory"];
   If[! DirectoryQ[dir], CreateDirectory[dir]];
   modes = Replace[OptionValue["Modes"], All :> Range[l, 1, -1]];
   modeOpts = FilterRules[Flatten[{opts}], Options[RWZSpectrum]];
   Do[
    base = FileNameJoin[{dir, SpectrumFileName[orbit, radiation, l, e]}];
    If[FileExistsQ[base <> ".done"] && FileExistsQ[base <> ".csv"],
     If[verbose, Print["e=", N[e], ": already computed (", base, ".csv)"]];
     AppendTo[files, base <> ".csv"]; Continue[]];
    temps = Table[
      temp = base <> "_tempmode_m" <> ToString[m];
      If[FileExistsQ[temp <> ".done"] && FileExistsQ[temp <> ".csv"],
       If[verbose, Print["l=", l, " m=", m, " e=", N[e], ": already computed"]],
       thrFile = temp <> "_thresholds.m";
       thr = If[FileExistsQ[thrFile], Get[thrFile], Automatic];
       With[{tmp = temp, tf = thrFile},
        s = runMode[orbit, radiation, l, m, e, Join[{"Thresholds" -> thr}, modeOpts],
          Put[#["Thresholds"], tf] &,
          FileExistsQ[tmp <> "_chunk" <> ToString[#] <> ".flag"] &,
          Function[{k, ws, cs},
           AppendFourierModesChunkCSV[tmp, e, l, m, ws, cs];
           Put["done", tmp <> "_chunk" <> ToString[k] <> ".flag"]]]];
       If[s === $Failed, Return[$Failed, Module]];
       Put["done", temp <> ".done"];
       Scan[DeleteFile, FileNames[FileNameTake[temp] <> "_chunk*.flag", DirectoryName[temp]]]];
      temp,
      {m, modes}];
    If[verbose, Print["e=", N[e], ": merging the modes into ", base, ".csv"]];
    MergeCSVFiles[base, temps];
    Scan[If[FileExistsQ[#], DeleteFile[#]] &,
     Flatten[{# <> ".csv", # <> ".done", # <> "_thresholds.m"} & /@ temps]];
    Put["done", base <> ".done"];
    AppendTo[files, base <> ".csv"],
    {e, eccs}];
   files];

End[];

EndPackage[];
