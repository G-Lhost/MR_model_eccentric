#!/usr/bin/env wolframscript
(* ::Package:: *)

(* Tests of the Main project against the spectra of the production runs.
   reference_values.m holds rows of the stored files ModesIn2e010000Critical.csv,
   ModesIn2e010000Homo.csv and ModesUp2e010000Homo.csv (l = 2, e = 1/10).

   Usage:  wolframscript -file RunTests.wls [tables=/folder/of/OneOver2iwAinData<l>.csv] [full=True] [parallel=True]
   Without tables, 1/W is computed from the homogeneous solutions and test 2 is skipped.

   1. Orbit:  Omega_star from the API and from both orbit packages.
   2. Wronskian: 1/W from the homogeneous solutions against the table, l = 2, omega = 3/10 and -1/5.
   3. Point:  C(omega) = i alpha/(omega - m Omega_star) at omega = 3/10 and -1/5, for m = 2 (Zerilli)
              and m = 1 (Regge-Wheeler): plunge In, homoclinic In and Up.
   4. Grid:   RWZSpectrum of the plunge (2,2) on omega = k/8, |omega| <= 1/2, written to a CSV file
              and read back.
   5. Band (full=True only, a few minutes per mode): frequency thresholds of the plunge (2,2) and
              (2,1), compared with the frequency range of the stored files.
   6. Parallel (parallel=True only, 2 subkernels): the grid of test 4 computed in parallel, and a
              checkpointed RWZSpectraRun of the same mode. *)

Get[FileNameJoin[{ParentDirectory[DirectoryName[$InputFileName]], "RWZSpectra.wl"}]];

args = Association[Rule @@@ (StringSplit[#, "=", 2] & /@ Select[Rest[$ScriptCommandLine], StringContainsQ[#, "="] &])];
If[KeyExistsQ[args, "tables"], $InverseWronskianDirectory = args["tables"]];
full = TrueQ[ToExpression[Lookup[args, "full", "False"]]];
parallel = TrueQ[ToExpression[Lookup[args, "parallel", "False"]]];
ref = Get[FileNameJoin[{DirectoryName[$InputFileName], "reference_values.m"}]];

$tolerance = 10^-8;
results = {};
report[name_, ok_, detail_] := (AppendTo[results, TrueQ[ok]];
   Print[If[TrueQ[ok], "PASS  ", "FAIL  "], name, "  ", detail]);
relErr[a_, b_] := If[b == 0, Abs[a], Abs[a - b]/Abs[b]];
sci[x_] := If[x == 0, "0",
   Module[{e = Floor[Log10[Abs[N[x]]]]}, ToString[Round[N[x]/10^e, 0.01]] <> "e" <> ToString[e]]];
label[r_] := StringJoin[r["Orbit"], " ", r["Radiation"], " (", ToString[r["l"]], ",", ToString[r["m"]], ") e=",
   ToString[r["e"], InputForm]];


(* 1. Orbit *)
report["Omega_star e=1/10",
  RWZOmegaStar[1/10] === HomoclinicOmegaStar[62/11] === CriticalPlungeOmegaStar[62/11] === (62/11)^(-3/2),
  RWZOmegaStar[1/10]];


(* 2. Wronskian: needs the table of l = 2 *)
If[Head[OneOver2iwAinDataFunction[2]] === InterpolatingFunction,
  Do[
   Module[{t0 = AbsoluteTime[], err},
    err = relErr[InverseWronskianFromSolutions[2, w], OneOver2iwAinDataFunction[2][w]];
    report["1/W from the homogeneous solutions l=2 omega=" <> ToString[w, InputForm], err < 10^-20,
     "relative error " <> sci[err] <> " (" <> ToString[Round[AbsoluteTime[] - t0]] <> " s)"]],
   {w, {3/10, -1/5}}],
  Print["SKIP  1/W: no table for l = 2, 1/W is computed from the homogeneous solutions"]];


(* 3. Point values *)
Do[
  Module[{t0 = AbsoluteTime[], a, c, err},
   a = RWZAlpha[r["Orbit"], r["Radiation"], r["l"], r["m"], r["e"], r["Omega"]];
   c = I a/(r["Omega"] - r["m"] RWZOmegaStar[r["e"]]);
   err = relErr[c, r["C"]];
   report[label[r] <> " omega=" <> ToString[r["Omega"], InputForm], err < $tolerance,
    "relative error " <> sci[err] <> " ("<> ToString[Round[AbsoluteTime[] - t0]] <> " s)"]],
  {r, Select[ref, #Type === "Point" &]}];


(* 4. Spectrum on a coarse grid, with CSV output *)
Module[{grid = Select[ref, #Type === "Grid" &], tmp = CreateDirectory[], spec, back, t0 = AbsoluteTime[]},
  spec = RWZSpectrum["plunge", "In", 2, 2, 1/10, "DeltaOmega" -> 1/8, "Thresholds" -> {-1/2, 1/2},
    "OutputFile" -> FileNameJoin[{tmp, "test"}], "Verbose" -> False];
  report["plunge (2,2) grid: frequencies", spec[[All, 1]] === grid[[All, "Omega"]], spec[[All, 1]]];
  report["plunge (2,2) grid: values", Max[MapThread[relErr, {spec[[All, 2]], grid[[All, "C"]]}]] < $tolerance,
   "max relative error " <> sci[Max[MapThread[relErr, {spec[[All, 2]], grid[[All, "C"]]}]]] <>
    " (" <> ToString[Round[AbsoluteTime[] - t0]] <> " s)"];
  back = ReadSpectrumCSV[FileNameJoin[{tmp, "test.csv"}]];
  report["plunge (2,2) grid: CSV round trip", Keys[back] === {{2, 2}} && back[{2, 2}] == spec, "test.csv"];
  DeleteDirectory[tmp, DeleteContents -> True]];


(* 6. Parallel path: the same grid on 2 subkernels restarted every 2 chunks, then a checkpointed
      RWZSpectraRun (|omega| <= 1/2, so that the band is cut at the same frequencies) *)
If[parallel,
  Module[{grid = Select[ref, #Type === "Grid" &], tmp = CreateDirectory[], spec, files, back, t0 = AbsoluteTime[]},
   spec = RWZSpectrum["plunge", "In", 2, 2, 1/10, "DeltaOmega" -> 1/8, "Thresholds" -> {-1/2, 1/2},
     "Parallel" -> True, "Kernels" -> 2, "ChunkSize" -> 3, "KernelRestartEvery" -> 2, "Verbose" -> False];
   report["plunge (2,2) grid, parallel",
    spec[[All, 1]] === grid[[All, "Omega"]] && Max[MapThread[relErr, {spec[[All, 2]], grid[[All, "C"]]}]] < $tolerance,
    "max relative error " <> sci[Max[MapThread[relErr, {spec[[All, 2]], grid[[All, "C"]]}]]] <>
     " (" <> ToString[Round[AbsoluteTime[] - t0]] <> " s)"];
   t0 = AbsoluteTime[];
   files = RWZSpectraRun["plunge", "In", 2, {1/10}, "OutputDirectory" -> tmp, "Modes" -> {2}, "OmegaCut" -> 1/2,
     "DeltaOmega" -> 1/8, "Parallel" -> True, "Kernels" -> 2, "ChunkSize" -> 3, "KernelRestartEvery" -> 2,
     "Verbose" -> False];
   back = If[MatchQ[files, {_String}], ReadSpectrumCSV[First[files]], <||>];
   report["plunge (2,2) RWZSpectraRun, parallel",
    FileNameTake[First[files]] === "ModesIn2e010000Critical.csv" && Keys[back] === {{2, 2}} &&
     back[{2, 2}][[All, 1]] === grid[[All, "Omega"]] &&
     Max[MapThread[relErr, {back[{2, 2}][[All, 2]], grid[[All, "C"]]}]] < $tolerance &&
     FileNames["*tempmode*", tmp] === {},
    "files " <> ToString[FileNameTake /@ FileNames["*", tmp]] <> " (" <> ToString[Round[AbsoluteTime[] - t0]] <> " s)"];
   CloseKernels[];
   DeleteDirectory[tmp, DeleteContents -> True]]];


(* 5. Frequency band *)
If[full,
  Do[
   Module[{t0 = AbsoluteTime[], neg, pos, dw = 1/2000},
    {neg, pos} = RWZFrequencyThresholds[r["Orbit"], r["Radiation"], r["l"], r["m"], r["e"]];
    report[label[r] <> " band",
     neg <= r["OmegaMin"] < neg + dw && pos - dw < r["OmegaMax"] <= pos,
     "thresholds " <> ToString[N[{neg, pos}]] <> ", stored range " <> ToString[N[{r["OmegaMin"], r["OmegaMax"]}]] <>
      " (" <> ToString[Round[AbsoluteTime[] - t0]] <> " s)"]],
   {r, Select[ref, #Type === "Band" && #Orbit === "plunge" &]}]];


Print[Count[results, True], "/", Length[results], " tests passed"];
Exit[If[And @@ results, 0, 1]];
