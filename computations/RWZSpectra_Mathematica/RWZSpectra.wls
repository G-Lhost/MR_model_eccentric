#!/usr/bin/env wolframscript
(* ::Package:: *)

(* Command-line interface to RWZSpectra.wl. Arguments are key=value pairs (no spaces around "="):

     orbit=homoclinic|plunge   radiation=In|Up   l=2   e={1/10,1/4}
     [m=2]  [wcut=3]  [dw=1/2000]  [precision=30]  [exponent=21]  [timeout=300]  [chunk=100]
     [out=results]  [parallel=True]  [kernels=8]  [tables=/folder/of/the/tables]

   Without m, every mode m = l, ..., 1 is computed and one file per eccentricity is written in
   "out" (checkpointed, an interrupted run resumes). With m, the single mode is written to
   out/Modes<radiation><l>e0<Round[10^5 e]>_m<m>.csv. Omitted values take the defaults of Paper II.
   Example:
     wolframscript -file RWZSpectra.wls orbit=homoclinic radiation=In l=2 "e={1/10}" out=results parallel=True *)

Get[FileNameJoin[{DirectoryName[$InputFileName], "RWZSpectra.wl"}]];

args = Association[Rule @@@ (StringSplit[#, "=", 2] & /@ Select[Rest[$ScriptCommandLine], StringContainsQ[#, "="] &])];
need[k_] := If[KeyExistsQ[args, k], args[k], Print["missing argument ", k, "=..."]; Exit[1]];
val[k_, default_] := If[KeyExistsQ[args, k], ToExpression[args[k]], default];

orbit = need["orbit"];
radiation = need["radiation"];
l = ToExpression[need["l"]];
eccs = Flatten[{ToExpression[need["e"]]}];
If[KeyExistsQ[args, "tables"], $InverseWronskianDirectory = args["tables"]];

opts = {"OmegaCut" -> val["wcut", Automatic], "DeltaOmega" -> val["dw", 1/2000],
   "WorkingPrecision" -> val["precision", 30], "OrderOfMagnitudeExponent" -> val["exponent", Automatic],
   "Timeout" -> val["timeout", 300], "ChunkSize" -> val["chunk", 100],
   "Parallel" -> TrueQ[val["parallel", False]], "Kernels" -> val["kernels", Automatic]};
out = If[KeyExistsQ[args, "out"], ExpandFileName[args["out"]], Directory[]];

Print["RWZSpectra: orbit=", orbit, " radiation=", radiation, " l=", l, " e=", eccs, " ", opts];
start = AbsoluteTime[];

If[KeyExistsQ[args, "m"],
  m = ToExpression[args["m"]];
  If[! DirectoryQ[out], CreateDirectory[out]];
  Do[
   RWZSpectrum[orbit, radiation, l, m, e,
    Append[opts, "OutputFile" -> FileNameJoin[{out, SpectrumFileName[orbit, radiation, l, e] <> "_m" <> ToString[m]}]]],
   {e, eccs}],
  Print["files: ", RWZSpectraRun[orbit, radiation, l, eccs, Append[opts, "OutputDirectory" -> out]]]];

Print["Runtime: ", Round[AbsoluteTime[] - start], " s"];
CloseKernels[];
