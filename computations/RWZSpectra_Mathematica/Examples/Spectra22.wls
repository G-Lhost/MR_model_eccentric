#!/usr/bin/env wolframscript
(* ::Package:: *)

(* Spectra of the (2,2) mode, by default with the settings of Paper II (step 1/2000, band of Eq. (84)
   with N = 21 for the homoclinic orbit and N = 12 for the critical plunge):

     homoclinic orbit, radiation at infinity (In) and at the horizon (Up),
     critical plunge, radiation at infinity (In).

   One CSV file per case is written in the output folder, in the format read by DataReader.wl
   (columns e, l, m, omega, ReC, ImC with C = i alpha/(omega - m Omega_star); here m = 2 only):

     ModesIn2e0<Round[10^5 e]>Homo.csv, ModesUp2e0<...>Homo.csv, ModesIn2e0<...>Critical.csv

   Arguments (key=value, all optional):
     e=1/10              eccentricity, as an exact number
     dw=1/2000           frequency step Delta omega, as an exact number
     Nhomoclinic=21      N of Eq. (84) for the homoclinic orbit: the band stops where |alpha| < |alpha(m Omega_star)|/10^N
     Nplunge=12          N of Eq. (84) for the critical plunge
     out=output          output folder (relative to the current directory); with settings other than the
                         defaults, the default is output_dw<dw>_N<Nhomoclinic>-<Nplunge>, e.g. output_dw1-1000_N21-12,
                         so that the spectra of different settings never share a folder (a folder that already
                         holds a finished spectrum is not recomputed)
     tables=/path        folder of the tables OneOver2iwAinData<l>.csv (default: Main/Data/InverseWronskian)
     parallel=True       distribute the frequencies over subkernels
     kernels=8           number of subkernels
     reference=/path     folder that holds Freq_data_homoclinic/ and Freq_data_critical/ (the spectra of
                         Paper II, computed with the default settings): the new spectra are compared with the
                         stored ones on their common frequencies, and the comparison is written to
                         out/comparison_22.txt

   Examples:
     wolframscript -file Spectra22.wls e=1/10 reference=/path/to/analysis_folder
     wolframscript -file Spectra22.wls e=1/10 dw=1/1000 Nplunge=10

   A run that is interrupted resumes where it stopped when started again with the same arguments. *)

Get[FileNameJoin[{ParentDirectory[DirectoryName[$InputFileName]], "RWZSpectra.wl"}]];

args = Association[Rule @@@ (StringSplit[#, "=", 2] & /@ Select[Rest[$ScriptCommandLine], StringContainsQ[#, "="] &])];
val[k_, default_] := If[KeyExistsQ[args, k], ToExpression[args[k]], default];

e = val["e", 1/10];
dw = val["dw", 1/2000];
nn = <|"homoclinic" -> val["Nhomoclinic", 21], "plunge" -> val["Nplunge", 12]|>;
If[! (ExactNumberQ[e] && ExactNumberQ[dw] && dw > 0),
  Print["Give e and dw as exact numbers (1/1000, not 0.001)."]; Exit[1]];
If[! AllTrue[nn, IntegerQ[#] && # > 0 &], Print["Nhomoclinic and Nplunge must be positive integers."]; Exit[1]];

defaultOut = If[dw === 1/2000 && nn === <|"homoclinic" -> 21, "plunge" -> 12|>, "output",
   "output_dw" <> StringReplace[ToString[dw, InputForm], "/" -> "-"] <> "_N" <> ToString[nn["homoclinic"]] <>
    "-" <> ToString[nn["plunge"]]];
out = ExpandFileName[Lookup[args, "out", defaultOut]];
If[KeyExistsQ[args, "tables"], $InverseWronskianDirectory = args["tables"]];
parallel = TrueQ[val["parallel", True]];
kernels = val["kernels", Automatic];

cases = {{"homoclinic", "In"}, {"homoclinic", "Up"}, {"plunge", "In"}};


(* ::Section:: *)
(*Spectra*)


Print["(2,2) spectra at e = ", e, ", step ", dw, ", N = ", nn["homoclinic"], " (homoclinic), ",
  nn["plunge"], " (plunge), output folder ", out];
files = Association@Table[
    Module[{t0 = AbsoluteTime[], f},
     Print["\n=== ", c[[1]], ", ", c[[2]]];
     f = RWZSpectraRun[c[[1]], c[[2]], 2, {e}, "Modes" -> {2}, "OutputDirectory" -> out,
       "DeltaOmega" -> dw, "OrderOfMagnitudeExponent" -> nn[c[[1]]],
       "Parallel" -> parallel, "Kernels" -> kernels];
     Print["=== ", c[[1]], ", ", c[[2]], ": ", Round[AbsoluteTime[] - t0], " s, ", f];
     c -> First[f]],
    {c, cases}];
If[parallel, CloseKernels[]];


(* ::Section:: *)
(*Comparison with stored spectra (optional)*)


(* Compares the (2,2) rows of the new file with those of the stored file on the same frequencies. *)
compare[new_, old_] := Module[{a, b, wa, wb, common, ca, cb, nz, d},
   a = ReadSpectrumCSV[new][{2, 2}]; b = ReadSpectrumCSV[old][{2, 2}];
   wa = a[[All, 1]]; wb = b[[All, 1]];
   common = Intersection[wa, wb];
   ca = AssociationThread[wa, a[[All, 2]]][[Key /@ common]] // Values;
   cb = AssociationThread[wb, b[[All, 2]]][[Key /@ common]] // Values;
   nz = Pick[Range[Length[cb]], Unitize[cb], 1];
   d = Abs[ca - cb];
   <|"rows (new, stored)" -> {Length[wa], Length[wb]},
    "same frequencies" -> (wa === wb),
    "band of the new file" -> N[{First[wa], Last[wa]}],
    "band of the stored file" -> N[{First[wb], Last[wb]}],
    "zeros at the same frequencies" -> (Unitize[ca] === Unitize[cb]),
    "max |dC| / max |C| (max over the stored spectrum)" -> N[Max[d]/Max[Abs[b[[All, 2]]]]],
    "max |dC| / |C| (C != 0)" -> If[nz === {}, 0, N[Max[d[[nz]]/Abs[cb[[nz]]]]]]|>];

If[KeyExistsQ[args, "reference"],
  Module[{ref = args["reference"], report},
   report = Table[
     Module[{old = FileNameJoin[{ref, If[c[[1]] === "homoclinic", "Freq_data_homoclinic", "Freq_data_critical"],
          "mode2", SpectrumFileName[c[[1]], c[[2]], 2, e] <> ".csv"}]},
      If[FileExistsQ[old],
       c -> compare[files[c], old],
       c -> "no stored file " <> old]],
     {c, cases}];
   Print["\n=== Comparison with ", ref];
   Scan[Print[#[[1]], "\n", If[AssociationQ[#[[2]]], Column[Normal[#[[2]]]], #[[2]]]] &, report];
   Export[FileNameJoin[{out, "comparison_22.txt"}],
    StringRiffle[Flatten@Table[{ToString[r[[1]]],
        If[AssociationQ[r[[2]]], KeyValueMap["  " <> #1 <> ": " <> ToString[#2, InputForm] &, r[[2]]], {"  " <> r[[2]]}]},
       {r, report}], "\n"], "Text"]]];
