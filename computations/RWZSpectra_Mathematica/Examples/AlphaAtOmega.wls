#!/usr/bin/env wolframscript
(* ::Package:: *)

(* alpha_lm(omega) and C_lm(omega) = i alpha/(omega - m Omega_star) at given frequencies (Paper II, Eq. 57).

   Arguments (key=value, no spaces around "="):
     orbit=homoclinic|plunge     (default homoclinic)
     radiation=In|Up             (default In; Up only for the homoclinic orbit)
     l=2  m=2                    mode (default 2, 2)
     e=1/10                      eccentricity, as an exact number
     "omega={1/4,1/2}"           one frequency or a list, as exact numbers (default 1/4)
     tables=/path                folder of the tables OneOver2iwAinData<l>.csv (default: Main/Data/InverseWronskian)
     precision=30                starting working precision
     reference=/path             folder that holds Freq_data_homoclinic/ and Freq_data_critical/: C(omega) is
                                 also read from the stored spectrum when omega is on its grid (step 1/2000)

   Example:
     wolframscript -file AlphaAtOmega.wls orbit=plunge l=2 m=2 e=1/10 "omega={1/4,1/2}" *)

Get[FileNameJoin[{ParentDirectory[DirectoryName[$InputFileName]], "RWZSpectra.wl"}]];

(* machine-number display of a result *)
show[x_] := ToString[N[x], InputForm];

args = Association[Rule @@@ (StringSplit[#, "=", 2] & /@ Select[Rest[$ScriptCommandLine], StringContainsQ[#, "="] &])];
val[k_, default_] := If[KeyExistsQ[args, k], ToExpression[args[k]], default];

orbit = Lookup[args, "orbit", "homoclinic"];
radiation = Lookup[args, "radiation", "In"];
l = val["l", 2]; m = val["m", 2];
e = val["e", 1/10];
omegas = Flatten[{val["omega", 1/4]}];
prec = val["precision", 30];
If[KeyExistsQ[args, "tables"], $InverseWronskianDirectory = args["tables"]];

If[! AllTrue[Join[{e}, omegas], ExactNumberQ],
  Print["Give e and omega as exact numbers (1/4, not 0.25)."]; Exit[1]];

os = RWZOmegaStar[e];
Print[orbit, ", ", radiation, ", (l, m) = (", l, ", ", m, "), e = ", e,
  ":  r_star = ", show[RWZSeparatrixRadius[e]], ",  m Omega_star = ", show[m os]];
Print["alpha(m Omega_star) (closed form) = ", show[RWZAlphaResonant[orbit, radiation, l, m, e]]];

(* stored spectrum, if asked *)
stored = If[KeyExistsQ[args, "reference"],
   Module[{f = FileNameJoin[{args["reference"],
        If[orbit === "plunge", "Freq_data_critical", "Freq_data_homoclinic"], "mode" <> ToString[l],
        SpectrumFileName[orbit, radiation, l, e] <> ".csv"}]},
    If[FileExistsQ[f], Association[Rule @@@ Lookup[ReadSpectrumCSV[f], Key[{l, m}], {}]],
     Print["no stored file ", f]; <||>]],
   <||>];

Do[
  Module[{t, a, c},
   {t, a} = AbsoluteTiming[RWZAlpha[orbit, radiation, l, m, e, w, "WorkingPrecision" -> prec]];
   c = If[NumericQ[a], I a/(w - m os), a];
   Print["\nomega = ", w, " (", N[w], "),  ", show[Round[t, 1/10]], " s"];
   Print["  alpha    = ", show[a]];
   Print["  C(omega) = ", show[c]];
   If[KeyExistsQ[stored, w],
    Print["  stored C = ", show[stored[w]], "   relative difference ",
     If[stored[w] == 0, "(stored value is 0)", show[Abs[c - stored[w]]/Abs[stored[w]]]]]]],
  {w, omegas}];