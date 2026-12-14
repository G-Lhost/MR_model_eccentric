#!/usr/bin/env wolframscript
(* ::Package:: *)

(* ==================================================================== *)
(*  Fluxes.wls    
(*Paper II= Transition to plunge in eccentric mass-asymmetric binary    *)
 coalescence: II. Implementation of Regge-Wheeler-Zerilli waveforms                                                      *)
(*                                                                      *)
(*  Energy and angular-momentum instantaneous fluxes radiated along 
the homoclinic orbit (and, with --orbit plunge, along the critical 
plunge),                                                                *)
(*  Paper II, :                                                         *)
(*    dE/du = 1/(64 Pi) Sum_lm D_l |d_u Psi_lm|^2                       *)
(*    dL/du = 1/(64 Pi) Sum_lm D_l Re[i m conj(Psi_lm) d_u Psi_lm]      *)
(*  per unit eps^2 (d/du -> d/dv at the horizon), tabulated against      *)
(*  the tortoise coordinate x = r + 2 log(r/2 - 1) of the particle.     *)
(*                                                                      *)
(*    part = "In"  ->  flux towards future null infinity                *)
(*    part = "Up"  ->  flux down the horizon                            *)
(*                                                                      *)
(*  Runs headless (cluster-friendly). Execute the script directly so    *)
(*  that the arguments reach it:                                        *)
(*                                                                      *)
(*    ./Fluxes.wls --orbit homoclinic --part In \                       *)
(*        --ecc 1/2 --lmax 8 --dw 1/2000 --nn 21 --n 80 --error 1/100   *)
(*                                                                      *)
(*  The form                                                            *)
(*    wolframscript -file Fluxes.wls -args --orbit homoclinic ...       *)
(*  works too. Every option has a default (see $config below);          *)
(*  --usage lists them.                                                 *)
(*                                                                      *)
(*  --content selects what is written:                                  *)
(*    total (default)  flux summed over (l,m), extrapolated in l:       *)
(*                     flux_data_<q>_<orbit>_<b>_tortoise.csv           *)
(*                     columns e, x, sr, FluxE|FluxL                    *)
(*    modes            contribution of every mode (l,m), l <= lmax,     *)
(*                     no extrapolation:                                *)
(*                     flux_data_<q>_modes_<orbit>_<b>_tortoise.csv     *)
(*                     columns e, x, sr, l, m, FluxE|FluxL              *)
(*    both             the two                                          *)
(*  <q> = energy | momentum, <b> = infinity | horizon.                  *)
(*  The modes use the same x grid as the total, and summing them over   *)
(*  m (and l <= lmax) gives the per-l terms of the total.               *)
(*                                                                      *)
(*  Safeguards: an existing output is never overwritten (use --out or   *)
(*  --force 1); the waveforms are screened for non-finite or vanishing  *)
(*  modes before use; a table with non-finite values is not written.    *)
(*  Each CSV comes with <name>.params.txt recording its settings.       *)
(* ==================================================================== *)


(* ::Section:: *)
(*Command line*)


$here = Which[
  StringQ[$InputFileName] && $InputFileName =!= "", DirectoryName[$InputFileName],
  Length[$ScriptCommandLine] > 0, DirectoryName[ExpandFileName[First[$ScriptCommandLine]]],
  True, Directory[]
];
$Path = Prepend[$Path, $here];

$config = <|
  "orbit"     -> "homoclinic",  (* "homoclinic" | "plunge"                      *)
  "part"      -> "In",          (* "In" (-> infinity) | "Up" (-> horizon)       *)
  "ecc"       -> {1/10,2/10,3/10,4/10,5/10,6/10,7/10,8/10, 9/10},         (* list of eccentricities                       *)
  "sr"        -> {1, -1},       (* radial branches: +1 outgoing, -1 ingoing     *)
  "lmax"      -> 8,             (* highest l actually computed from data        *)
  "dw"        -> 1/2000,        (* frequency grid step                          *)
  "nn"        -> Automatic,     (* truncation order N, Eq. (84); Automatic: 21 homoclinic, 12 plunge *)
  "n"         -> 80,            (* n + 1 Chebyshev nodes in tortoise x          *)
  "error"     -> 1/1000,         (* relative tolerance fixing l_cut              *)
  "fitfrom"   -> 3,             (* tail fit on l = fitfrom + 1, ..., lmax (3: l = 4..8) *)
  "content"   -> "total",       (* "total" | "modes" | "both" (see header)      *)
  "out"       -> Automatic,     (* output basename; Automatic -> derived        *)
  "outdir"    -> Automatic,     (* output directory; Automatic -> script dir    *)
  "force"     -> 0              (* 1 = overwrite outputs / ignore data warnings *)
|>;

parseValue[key_, s_String] := Switch[key,
  "ecc" | "sr", ToExpression /@ StringSplit[s, ","],
  "orbit" | "part" | "content" | "out" | "outdir", s,
  _, ToExpression[s]
];

usage[] := (
  Print["Usage: ./Fluxes.wls [--key value ...]"];
  Print["   or: wolframscript -file Fluxes.wls -args [--key value ...]"];
  Print[""];
  Print["  key       default"];
  Print["  --------  -------"];
  Do[Print["  ", StringPadRight[k, 10], $config[k]], {k, Keys[$config]}];
  Print[""];
  Print["  Lists are comma-separated, e.g. --ecc 1/10,1/2,7/10 --sr 1,-1"];
  Print["  Numbers may be exact, e.g. --dw 1/2000 --error 1/100"];
  Exit[0]
);

Module[{args, k, v},
  (* When invoked as "wolframscript -file ... -args ...", the -args token itself
     shows up in $ScriptCommandLine: drop it so that both calling forms give the
     same list. *)
  args = DeleteCases[Rest[$ScriptCommandLine], "-args" | "--args"];
  If[MemberQ[args, "--usage" | "--help" | "-h"], usage[]];
  While[Length[args] >= 1,
    k = First[args];
    If[! StringStartsQ[k, "--"] || Length[args] < 2,
      Print["Malformed argument: ", k]; usage[]];
    k = StringDrop[k, 2];
    v = args[[2]];
    If[! KeyExistsQ[$config, k],
      Print["Unknown option: --", k]; usage[]];
    $config[k] = parseValue[k, v];
    args = Drop[args, 2];
  ];
];

$orbit   = $config["orbit"];
$part    = $config["part"];
$eccList = $config["ecc"];
$srList  = $config["sr"];
$lmax    = $config["lmax"];
$dw      = $config["dw"];
$nn      = If[$config["nn"] === Automatic, If[$config["orbit"] === "plunge", 12, 21], $config["nn"]];
$npts    = $config["n"];
$relErr  = $config["error"];
$fitFrom = $config["fitfrom"];
$content = $config["content"];
If[! MemberQ[{"total", "modes", "both"}, $content],
  Print["--content must be total, modes or both, not ", $content]; Exit[1]];
$kinds = Switch[$content, "total", {"total"}, "modes", {"modes"}, "both", {"total", "modes"}];

$force  = TrueQ[$config["force"] == 1];
$outDir = If[$config["outdir"] === Automatic, $here, $config["outdir"]];
$outBase = If[$config["out"] === Automatic,
  "flux_data_" <> $orbit <> "_" <> If[$part === "In", "infinity", "horizon"] <> "_tortoise",
  $config["out"]];

(* The critical plunge has a single radial branch (the particle falls in), whereas
   the homoclinic orbit is traversed twice, outbound and then inbound. *)
If[$orbit === "plunge", $srList = {1}];

Print["=== Fluxes.wls"];
Print["  orbit=", $orbit, "  part=", $part, "  lmax=", $lmax,
      "  dw=", ToString[$dw, InputForm], "  NN=", $nn];
Print["  ecc=", ToString[$eccList, InputForm], "  sr=", ToString[$srList, InputForm],
      "  n=", $npts, "  relError=", ToString[$relErr, InputForm], "  content=", $content];


(* ::Section:: *)
(*Packages*)


Get["Geodesics`"];
Get["DataReader`"];


(* ::Section:: *)
(*Radial coordinates*)


rOfEcc[ecc_] := (6 + 2 ecc)/(1 + ecc);          (* r_s : unstable circular / separatrix radius *)
raOfEcc[ecc_] := (6 + 2 ecc)/(1 - ecc);         (* apoapsis of the homoclinic orbit            *)

rToTortoise[r_] := r + 2 Log[r/2 - 1];
TortoiseToR[x_] := 2 (1 + ProductLog[Sqrt[E^(-2 + x)]]);

ChebyshevGrid[a_, b_, n_] := (a + b)/2 + ((a - b)/2) Cos[Range[0, n] (Pi/n)];

(* Grid in the tortoise coordinate x covering the radial domain of the trajectory. Chebyshev
   nodes cluster the points at the endpoints, where the trajectory slows down and
   the flux varies fastest. *)
XGrid[ecc_, n_] := Module[{rs, ra, rmin, rmax},
  rs = rOfEcc[ecc];
  Switch[$orbit,
    "plunge",     rmin = 2 + 10^(-40);  rmax = rs - 10^(-40),
    "homoclinic", ra = raOfEcc[ecc]; rmin = rs + 10^(-10); rmax = ra - 10^(-10)
  ];
  ChebyshevGrid[rToTortoise[rmin], rToTortoise[rmax], n]
];

(* Boundary time w = t_G(r_p(x), sr) of the particle at node x (u at infinity, v at the horizon). *)
UOfX[x_, ecc_, sr_] := Re[N[tp[TortoiseToR[x], rOfEcc[ecc], sr], 60]];


(* ::Section:: *)
(*Modes*)


DD[l_] := (l + 2) (l + 1) l (l - 1);

(* For each l: m = l, l-1, ..., 1, then -1, -2, ..., -l. m = 0 is excluded, as in
   Paper II (Sec. VI B): these modes need a separate treatment. *)
ModesOfL[l_] := Join[Table[{l, l - i}, {i, 0, l - 1}], Table[{l, -i}, {i, 1, l}]];
$modes = Flatten[Table[ModesOfL[l], {l, 2, $lmax}], 1];

Print["  ", Length[$modes], " modes (l = 2..", $lmax, ")"];


(* ::Section:: *)
(*Loading the waveforms*)


(* Psi and Psi' per {ecc, l, m}. *)
$psi = <||>;
$dpsi = <||>;

(* Text progress bar (a headless run has no front end for Monitor). *)
progressBar[done_, total_, label_] := Module[{width = 30, filled},
  filled = Round[width done/total];
  WriteString["stdout",
    "\r  [", StringRepeat["#", filled], StringRepeat[".", width - filled], "] ",
    ToString[done], "/", ToString[total], "  ", label, "        "];
  If[done >= total, WriteString["stdout", "\n"]];
];

LoadWaveforms[] := Module[{count = 0, total = Length[$eccList] Length[$modes], w, t0},
  t0 = AbsoluteTime[];
  Do[
    Do[
      w = \[Psi][mode[[1]], mode[[2]], ecc, $part, $orbit, $dw, $nn];
      If[w === $Failed,
        WriteString["stdout", "\n"];
        Print["  !! no data for l=", mode[[1]], " m=", mode[[2]], " e=", ecc,
              " part=", $part, " orbit=", $orbit, " dw=", $dw];
        Exit[1]
      ];
      $psi[{ecc, mode[[1]], mode[[2]]}] = w;
      $dpsi[{ecc, mode[[1]], mode[[2]]}] = Derivative[1][w];
      count++;
      progressBar[count, total,
        "e=" <> ToString[ecc, InputForm] <> " (l,m)=" <> ToString[mode, InputForm]];
      , {mode, $modes}];
    , {ecc, $eccList}];
  Print["  loaded ", total, " waveforms in ",
    Round[AbsoluteTime[] - t0, 0.1], " s"];
];


(* ::Subsection:: *)
(*Waveform sanity check*)


(* A corrupt or truncated mode file still gives a well-formed waveform. Each mode is
   therefore probed on a few points of its own time window for non-finite values,
   for being identically zero, and for an amplitude far above the other modes of
   the same l. The check only reports; it never edits the data. *)

(* One-line scientific notation for terminal messages. *)
sciString[x_?NumericQ] := Module[{v = N[x], e, m},
  If[v == 0, Return["0"]];
  e = Floor[Log10[Abs[v]]];
  m = v/10^e;
  ToString[NumberForm[m, {3, 1}]] <> "e" <> ToString[e]
];
sciString[x_] := ToString[x, InputForm];

CheckWaveforms[] := Module[{probes, report = {}, warn = {}, byL, t0},
  t0 = AbsoluteTime[];
  Print["  checking loaded waveforms ..."];

  (* probe points inside the window built for this mode (outside it only the analytic terms of Eq. 66 remain) *)
  probes[ecc_, mode_] := Module[{w, a, b},
    w = TimeWindow[mode[[1]], mode[[2]], ecc, $part, $orbit, $dw, $nn];
    If[! MatchQ[w, {_?NumericQ, _?NumericQ}], Return[$Failed]];
    {a, b} = w;
    Rest[Most[Subdivide[N[a], N[b], 9]]]
  ];

  Do[
    Module[{amps},
      amps = Association@Table[
        Module[{us = probes[ecc, mode], v},
          (* Indeterminate, so that such a mode is not also reported as zero below *)
          If[us === $Failed,
            AppendTo[report, {ecc, mode, "no usable time window"}];
            mode -> Indeterminate,
            v = $psi[{ecc, mode[[1]], mode[[2]]}] /@ us;
            If[! AllTrue[v, NumericQ] || ! AllTrue[Abs[v], NumberQ[#] && ! (# > 10^300) &],
              AppendTo[report, {ecc, mode, "non-finite values"}]];
            mode -> Max[Abs[N[Select[v, NumericQ]]], 0]
          ]
        ], {mode, $modes}];

      Do[If[TrueQ[amps[mode] == 0],
        AppendTo[report, {ecc, mode, "identically zero on its own window"}]],
        {mode, $modes}];

      (* Only modes much LARGER than the median of their l are flagged: small-|m|
         modes are legitimately suppressed by orders of magnitude. *)
      byL = GroupBy[$modes, First];
      Do[Module[{block = byL[l], med},
          med = Median[Select[amps[#] & /@ block, # > 0 &]];
          If[NumericQ[med] && med > 0,
            Do[If[TrueQ[amps[mode] > 0] && TrueQ[amps[mode]/med > 10^4],
                AppendTo[warn, {ecc, mode,
                  "amplitude " <> sciString[amps[mode]/med] <>
                  " times the median of l=" <> ToString[l]}]],
              {mode, block}]]
        ], {l, Keys[byL]}];
    ],
    {ecc, $eccList}];

  (* Outliers are informational; only unusable data (non-finite or zero) stops the run. *)
  If[warn =!= {},
    Print["  ~  ", Length[warn], " amplitude outlier(s) (informational):"];
    Do[Print["       e=", ToString[r[[1]], InputForm], "  (l,m)=",
        ToString[r[[2]], InputForm], "  ", r[[3]]], {r, Take[warn, UpTo[10]]}];
    If[Length[warn] > 10, Print["       ... and ", Length[warn] - 10, " more"]]];

  If[report === {},
    Print["  ", Length[$eccList] Length[$modes], " waveforms usable  (",
      Round[AbsoluteTime[] - t0, 0.1], " s)"],
    Print["  !! ", Length[report], " unusable waveform(s):"];
    Do[Print["       e=", ToString[r[[1]], InputForm], "  (l,m)=",
        ToString[r[[2]], InputForm], "  ", r[[3]]], {r, Take[report, UpTo[40]]}];
    If[Length[report] > 40, Print["       ... and ", Length[report] - 40, " more"]];
    If[! TrueQ[$force],
      Print["  !! refusing to compute fluxes from unusable data."];
      Print["     Re-generate the offending mode files, or pass --force 1 to"];
      Print["     continue anyway."];
      Exit[1]];
    Print["  !! --force given: continuing despite the warnings above."]
  ];
];


(* ::Section:: *)
(*Flux*)


(* Paper II, Eq. (94), at retarded time u (advanced time v at the horizon):
     dE/du = (1/64 Pi) Sum_lm D_l |dPsi_lm/du|^2
     dL/du = (1/64 Pi) Sum_lm D_l Re[i m conj(Psi_lm) dPsi_lm/du]
   For an equatorial orbit only one parity contributes to each (l, m).
   ModeFluxes gives both quantities for one mode; FluxPerL sums over m. *)
ModeFluxes[ecc_, l_, m_, u_] := Module[{p = $psi[{ecc, l, m}][u], dp = $dpsi[{ecc, l, m}][u]},
  (1/(64 Pi)) DD[l] {Abs[dp]^2, Re[I m Conjugate[p] dp]}];

FluxPerMode["Energy", ecc_, l_, m_, u_] := (1/(64 Pi)) DD[l] Abs[$dpsi[{ecc, l, m}][u]]^2;

FluxPerMode["Momentum", ecc_, l_, m_, u_] := ModeFluxes[ecc, l, m, u][[2]];

FluxPerL[label_, ecc_, l_, u_] := Total[FluxPerMode[label, ecc, l, #[[2]], u] & /@ ModesOfL[l]];


(* ::Subsection:: *)
(*Extrapolation in l*)


(* The flux per multipole falls off exponentially in l (Paper II, Fig. 15). Fitting
   log|F_l| = log a + b l on the multipoles l = fitfrom + 1, ..., lmax extends the sum
   beyond lmax. *)

(* lvar must stay local: a global fit variable can be captured by an outer iterator. *)
ExponentialTailFit[data_List] := Module[{usable, drop, tail, fit, params, lvar},
  (* non-positive entries would give Log[0] in the fit *)
  usable = Select[data, NumericQ[#[[2]]] && Positive[#[[2]]] &];

  (* fewer than 3 usable multipoles: no extrapolation ("a" -> 0) *)
  If[Length[usable] < 3,
    Return[<|"a" -> 0., "b" -> 0., "RSquared" -> Indeterminate, "degenerate" -> True|>]];

  drop = Min[Max[$fitFrom - 1, 0], Max[Length[usable] - 3, 0]];
  tail = ({#[[1]], Log[#[[2]]]} &) /@ Drop[usable, drop];
  fit = LinearModelFit[tail, lvar, lvar];
  params = fit["BestFitParameters"];
  <|"a" -> Exp[params[[1]]], "b" -> params[[2]],
    "RSquared" -> fit["AdjustedRSquared"], "degenerate" -> False|>
];

(* Fit parameters (a, b) at each grid node, interpolated in x; memoised per (label, ecc, sr). *)
TailParameters[label_, ecc_, sr_] := TailParameters[label, ecc, sr] =
  Module[{xs, rows, u, data},
    xs = XGrid[ecc, $npts];
    rows = Table[
      u = UOfX[x, ecc, sr];
      data = Table[{l, Abs[FluxPerL[label, ecc, l, u]]}, {l, 2, $lmax}];
      {x, ExponentialTailFit[data]},
      {x, xs}];
    <|"a" -> Interpolation[{#[[1]], #[[2]]["a"]} & /@ rows],
      "b" -> Interpolation[{#[[1]], #[[2]]["b"]} & /@ rows]|>
  ];

(* Contribution of multipole l: real data if l <= lmax, extrapolation otherwise. *)
Contribution[label_, ecc_, sr_, x_, l_] :=
  If[l <= $lmax,
    FluxPerL[label, ecc, l, UOfX[x, ecc, sr]],
    Module[{p = TailParameters[label, ecc, sr]}, p["a"][x] Exp[p["b"][x] l]]
  ];

(* l_cut: smallest l at which two consecutive multipoles differ by less than
   relErr times the l = 2 contribution. *)
FindLCut[label_, ecc_, sr_, x_] := Module[{ref, l, cur, next, guard = 0},
  ref = Abs[Contribution[label, ecc, sr, x, 2]];
  If[ref == 0, Return[2]];
  l = 2;
  cur = Contribution[label, ecc, sr, x, 2];
  While[True,
    next = Contribution[label, ecc, sr, x, l + 1];
    If[Abs[(next - cur)/ref] <= $relErr, Return[l + 1]];
    cur = next; l++;
    guard++;
    If[guard > 200, Return[l]]
  ]
];

SelectLCut[label_] := Max[Table[
  Max[Table[FindLCut[label, ecc, sr, x], {x, XGrid[ecc, $npts]}]],
  {ecc, $eccList}, {sr, $srList}]];

TotalFlux[label_, ecc_, sr_, x_, lcut_] :=
  Sum[Contribution[label, ecc, sr, x, l], {l, 2, lcut}];


(* ::Section:: *)
(*Generation and export*)


GenerateFluxData[label_] := Module[{lcut, rows, xs, t0},
  Print["  [", label, "] searching l_cut ..."];
  t0 = AbsoluteTime[];
  lcut = SelectLCut[label];
  Print["  [", label, "] l_cut = ", lcut,
        "  (", Round[AbsoluteTime[] - t0, 0.1], " s)"];

  t0 = AbsoluteTime[];
  Module[{done = 0, total = Length[$eccList] Length[$srList] ($npts + 1)},
    rows = Flatten[Table[
      xs = XGrid[ecc, $npts];
      Table[
        done++;
        progressBar[done, total,
          label <> " e=" <> ToString[ecc, InputForm] <> " sr=" <> ToString[sr, InputForm]];
        {ecc, N[x, 30], sr, TotalFlux[label, ecc, sr, x, lcut]},
        {x, xs}],
      {ecc, $eccList}, {sr, $srList}], 2];
  ];
  Print["  [", label, "] ", Length[rows], " points  (",
        Round[AbsoluteTime[] - t0, 0.1], " s)"];
  {lcut, rows}
];

(* Mode contributions on the same x grid: one row {e, x, sr, l, m, flux} per mode
   and node, for l <= lmax only (no extrapolation in l). Psi and Psi' are
   evaluated once per mode and node for both quantities. *)
GenerateModeFluxData[] := Module[{rowsE = {}, rowsL = {}, t0, done = 0, total, u, xs, f},
  t0 = AbsoluteTime[];
  total = Length[$eccList] Length[$srList] ($npts + 1);
  rowsE = Reap[rowsL = Reap[
       Do[
        xs = XGrid[ecc, $npts];
        Do[
         done++;
         progressBar[done, total, "modes e=" <> ToString[ecc, InputForm] <>
           " sr=" <> ToString[sr, InputForm]];
         u = UOfX[x, ecc, sr];
         Do[
          f = N[ModeFluxes[ecc, mode[[1]], mode[[2]], u]];  (* machine reals, as in the total files *)
          Sow[{ecc, N[x, 30], sr, mode[[1]], mode[[2]], f[[1]]}, "E"];
          Sow[{ecc, N[x, 30], sr, mode[[1]], mode[[2]], f[[2]]}, "L"],
          {mode, $modes}],
         {x, xs}],
        {ecc, $eccList}, {sr, $srList}],
       "L"][[2]], "E"][[2]];
  rowsE = If[rowsE === {}, {}, First[rowsE]];
  rowsL = If[rowsL === {}, {}, First[rowsL]];
  Print["  [modes] ", Length[rowsE], " rows per quantity  (",
        Round[AbsoluteTime[] - t0, 0.1], " s)"];
  <|"Energy" -> rowsE, "Momentum" -> rowsL|>
];

(* flux_data_<q>[_modes]_<orbit>_<part>_tortoise.csv; a custom --out without the
   "flux_data_" prefix gets the quantity (and _modes) appended instead. *)
OutputFile[label_, kind_ : "total"] := Module[{suffix},
  suffix = If[label === "Energy", "energy", "momentum"] <> If[kind === "modes", "_modes", ""];
  FileNameJoin[{$outDir,
    If[StringContainsQ[$outBase, "flux_data_"],
      StringReplace[$outBase, "flux_data_" -> "flux_data_" <> suffix <> "_"],
      $outBase <> "_" <> suffix] <> ".csv"}]
];

(* Refuse to overwrite an existing output unless --force 1 (checked before the long part). *)
CheckOutputs[] := Module[{existing},
  existing = Select[Flatten[Table[OutputFile[q, k], {k, $kinds}, {q, {"Energy", "Momentum"}}]],
    FileExistsQ];
  If[existing =!= {} && ! TrueQ[$force],
    Print[""];
    Print["  !! these output files already exist:"];
    Do[Print["       ", f, "   (", DateString[FileDate[f], {"Year", "-", "Month", "-", "Day",
        " ", "Hour", ":", "Minute"}], ", ", FileByteCount[f], " bytes)"], {f, existing}];
    Print["  !! refusing to overwrite. Use --out <basename> to write elsewhere,"];
    Print["     or --force 1 to overwrite on purpose."];
    Exit[1]
  ];
];

(* Companion file recording the settings that produced the CSV. *)
WriteProvenance[label_, file_, lcut_, nrows_, kind_ : "total"] := Module[{meta},
  meta = {
    "file"      -> FileNameTake[file],
    "content"   -> kind,
    "columns"   -> If[kind === "modes", "e, x, sr, l, m, flux", "e, x, sr, flux"],
    "written"   -> DateString["ISODateTime"],
    "orbit"     -> $orbit,
    "part"      -> $part,
    "quantity"  -> label,
    "ecc"       -> ToString[$eccList, InputForm],
    "sr"        -> ToString[$srList, InputForm],
    "dw"        -> ToString[$dw, InputForm],
    "NN"        -> $nn,
    "lmax"      -> $lmax,
    "l_cut"     -> lcut,
    "n_nodes"   -> $npts,
    "relError"  -> ToString[$relErr, InputForm],
    "fitfrom"   -> $fitFrom,
    "rows"      -> nrows
  };
  Export[StringReplace[file, ".csv" -> ".params.txt"],
    StringRiffle[(First[#] <> " = " <> ToString[Last[#]]) & /@ meta, "\n"], "Text"];
];

(* Rows whose flux is not a finite real number, whatever the upstream cause. *)
BadRows[rows_] := Select[rows,
  ! (NumericQ[Last[#]] && Element[Last[#], Reals] && Abs[N[Last[#]]] < Infinity) &];

ValidateRows[label_, rows_] := Module[{bad = BadRows[rows]},
  If[bad =!= {},
    Print[""];
    Print["  !! [", label, "] ", Length[bad], " of ", Length[rows],
          " flux values are not finite real numbers:"];
    Do[Print["       e=", ToString[r[[1]], InputForm],
             "  x=", NumberForm[N[r[[2]]], {8, 4}],
             "  sr=", r[[3]], If[Length[r] == 6, "  (l,m)=" <> ToString[r[[4 ;; 5]]], ""],
             "  ->  ", Last[r]],
      {r, Take[bad, UpTo[10]]}];
    If[Length[bad] > 10, Print["       ... and ", Length[bad] - 10, " more"]];
    If[! TrueQ[$force],
      Print["  !! refusing to write a flux table containing these values."];
      Print["     Check the mode files for this orbit/part, or pass --force 1."];
      Exit[1]];
    Print["  !! --force given: writing the table anyway."]
  ];
  rows
];

ExportFlux[label_, rows_, lcut_, kind_ : "total"] := Module[{header, file},
  ValidateRows[label, rows];
  header = Join[{"e", "x", "sr"}, If[kind === "modes", {"l", "m"}, {}],
    {If[label === "Energy", "FluxE", "FluxL"]}];
  file = OutputFile[label, kind];
  Export[file, Prepend[rows, header]];
  WriteProvenance[label, file, lcut, Length[rows], kind];
  Print["  wrote ", file];
  Print["  wrote ", StringReplace[file, ".csv" -> ".params.txt"]];
  file
];


(* ::Section:: *)
(*Main*)


(* Output check first, so that a refused run stops before the long part. *)
CheckOutputs[];

LoadWaveforms[];
CheckWaveforms[];

If[MemberQ[$kinds, "total"],
  Do[
    Module[{lcut, rows},
      {lcut, rows} = GenerateFluxData[label];
      ExportFlux[label, rows, lcut]
    ],
    {label, {"Energy", "Momentum"}}
  ]];

If[MemberQ[$kinds, "modes"],
  Module[{rows = GenerateModeFluxData[]},
    Do[ExportFlux[label, rows[label], "none (l <= lmax, mode by mode)", "modes"],
      {label, {"Energy", "Momentum"}}]
  ]];

Print["=== done"];
