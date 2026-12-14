(* ::Package:: *)

(* ====================================================================== *)
(*  DataReader.wl                                                         *)
(*                                                                        *)
(*  Reads the tabulated spectra i alpha_lm(omega)/(omega - m Omega_star)  *)
(*  of the Regge-Wheeler (odd) / Zerilli (even) master functions and      *)
(*  turns them into time-domain waveforms Psi_lm(u) and strains           *)
(*  h_lm(u)/epsilon.                                                      *)
(*  Conventions and equation numbers refer to Paper II (RWZ waveforms     *)
(*  of the homoclinic orbit and of the critical plunge).                  *)
(*                                                                        *)
(*  Pipeline, for m > 0 (negative m follow from Psi_{l,-m} =              *)
(*  (-1)^m conj(Psi_lm)):                                                 *)
(*    1. DataModes: read i alpha(omega)/(omega - m Omega_star) on a uniform  *)
(*       grid and truncate it to [omega_-, omega_+], the widest band      *)
(*       where |alpha| > |alpha(m Omega_star)| 10^-N                      *)
(*    2. subtract the pole, S_reg = spectrum - g_sigma(omega)             *)
(*    3. multiply S_reg by the smooth window FinalFilter, which goes      *)
(*       to zero at both ends of [omega_-, omega_+] (a step added to      *)
(*       Eqs. 64-66, which softens the cut-off of the band)               *)
(*    4. inverse transform S_reg on the time grid of                      *)
(*    5. add back the analytic endpoint terms                             *)
(*                                                                        *)
(*  TIME GRID. Two candidate steps:                                       *)
(*    dtDFT     = 2 Pi / (omega_f - omega_i)                              *)
(*    dtNyquist = Pi / Max[|omega_i|, |omega_f|]                          *)
(*  and dt = Min[dtDFT, dtNyquist/q], q = $DefaultOversampling = 4. The   *)
(*  window T = (n-1) dt ends at tf = T/2 (homoclinic) or                  *)
(*  tf = Max[T/10, 120] (plunge).                                         *)
(*  If the signal has not decayed at both ends of the window, q is halved *)
(*  and the transform rebuilt, down to q = 1, where dt = dtNyquist (T     *)
(*  reaches 2 Pi/dOmega only for a band symmetric about omega = 0).       *)
(*  The homoclinic waveform never decays at the ends:                     *)
(*  taper it before computing a mismatch (Mismatch`PlanckTaper).          *)
(*  Use TimeWindow / TimeWindowInfo for the window actually built.        *)
(* ====================================================================== *)

(* Inverse Wronskian 1/(2 i omega A^inc_l) (InverseWronskian.wl, same folder): read from the tables, or computed
   from the homogeneous solutions when a table is missing.
   Loaded before BeginPackage so that $InverseWronskianDirectory stays accessible. *)
Get[FileNameJoin[{
	If[StringQ[$InputFileName] && $InputFileName =!= "", DirectoryName[$InputFileName], Directory[]],
	"InverseWronskian.wl"}]];

BeginPackage["DataReader`", {"InverseWronskian`"}]


(* ::Title:: *)
(*Reader of the Fourier-domain data*)


(* ::Chapter:: *)
(*Public interface*)


(* ===== DATA LOCATION ===== *)

$DataReaderDirectory::usage =
"$DataReaderDirectory is the directory in which DataReader looks for
Freq_data_critical/ and Freq_data_homoclinic/. Initialised to the directory of
DataReader.wl; change it with SetDataDirectory.";

SetDataDirectory::usage =
"SetDataDirectory[dir] changes the root directory of the Fourier-mode data and
clears the read cache and the memoised waveforms.";

$DataModesDirectoryOrder::usage =
"$DataModesDirectoryOrder is the list of directory suffixes tried, in order,
when looking for <root>/mode<l><suffix>. Default {\"\"}, i.e. mode<l>/.";


(* ===== MODE IMPORT ===== *)

DataModes::usage =
"DataModes[l, m, ecc, part, orbit, \[CapitalDelta]\[Omega], N] reads the Fourier modes
i \[Alpha](\[Omega])/(\[Omega] - m \[CapitalOmega]\[Star]) of the mode (l, m > 0), downsampled to the step \[CapitalDelta]\[Omega],
and returns <|\"e\", \"l\", \"m\", \"FourierModes\" -> {{\[Omega], value}, ...}|>.
The list is truncated to [\[Omega]-, \[Omega]+], the widest band on which
|\[Alpha](\[Omega])| > |\[Alpha](m \[CapitalOmega]\[Star])| 10^-N.
N = Automatic (default) gives N = 21 for \"homoclinic\" and N = 12 for \"plunge\";
N > 21 keeps the whole file.
part is \"In\" (radiation at infinity) or \"Up\" (radiation at the horizon);
orbit is \"homoclinic\" or \"plunge\".";

DataModesFile::usage =
"DataModesFile[l, part, ecc, orbit] returns the path of the CSV file holding
this set of parameters, or $Failed if there is none.
DataModesFile[l, part, ecc, orbit, \[CapitalDelta]\[Omega]] prefers, among the candidates, a file whose
native step divides \[CapitalDelta]\[Omega]. The search walks the directories of $DataModesDirectoryOrder.";

DataModesInfo::usage =
"DataModesInfo[l, m, ecc, part, orbit] returns the file path, the native \[Omega] step
(\"NativeStep\"), the \[Omega] bounds and the number of points of a mode. The step
\[CapitalDelta]\[Omega] passed to DataModes must be an integer multiple of the native step.";

AvailableEccentricities::usage =
"AvailableEccentricities[l, part, orbit] returns the sorted list of the
eccentricities for which a mode file exists.";


(* ===== KERNELS ===== *)

KOddIn::usage =
"KOddIn[l, m, rs, \[Omega], rp, sr, X, dX] returns the source kernel (Paper II, Eq. 34)
K = A X/f - B d/dr[X/f], f = 1 - 2/r, of the odd (Regge-Wheeler) sector, evaluated at rp on the
radial branch sr, for the homogeneous solution X = X^in given as a function (dX = dX/dr).";
KEvenIn::usage =
"KEvenIn[l, m, rs, \[Omega], rp, sr, X, dX]: as KOddIn, for the even (Zerilli) sector and X = X^in.";
KOddUp::usage =
"KOddUp[l, m, rs, \[Omega], rp, sr, X, dX]: as KOddIn, for X = X^up.";
KEvenUp::usage =
"KEvenUp[l, m, rs, \[Omega], rp, sr, X, dX]: as KOddIn, for the even sector and X = X^up.";

coeffstar::usage =
"coeffstar[l, m, rs, part, orbit] returns {\[Alpha]\[Star], K\[Star]1, K\[Star]2, 1/W\[Star]} at \[Omega]\[Star] = |m| \[CapitalOmega]\[Star]:
\[Alpha](\[Omega]\[Star]) (Paper II, Eq. 62), the kernels on the branches sr = +1 and sr = -1
(equal for the plunge) and the inverse Wronskian 1/W(\[Omega]\[Star]), W = 2 i \[Omega] A^inc.
Memoised.";


(* ===== FOURIER TRANSFORMS ===== *)

InverseDFT::usage =
"InverseDFT[data, \[Omega]i, \[Omega]f, tf] computes the inverse Fourier transform
(1/2\[Pi]) Integral d\[Omega] e^(-i \[Omega] t) data(\[Omega]) of samples on a uniform grid from \[Omega]i to \[Omega]f, on the
time grid of step Min[2\[Pi]/(\[Omega]f-\[Omega]i), \[Pi]/Max[|\[Omega]i|,|\[Omega]f|]/q] ending at tf.
InverseDFT[data, \[Omega]i, \[Omega]f, tf, q] sets the oversampling factor q (default
$DefaultOversampling). Returns {{t, value}, ...}. The window is never widened here; \[Psi] does that.";

DFT::usage =
"DFT[data, ti, tf, \[Omega]f] computes the forward transform Integral dt e^(i \[Omega] t) data(t) of
samples on a uniform grid from ti to tf; the frequency grid ends at \[Omega]f.";

$DefaultOversampling::usage =
"$DefaultOversampling is the factor a of Paper II,: the time step is
Min[2\[Pi]/(\[Omega]+ - \[Omega]-), \[Pi]/(a |\[Omega]|max)]. Larger means finer resolution and a shorter window. Default 4.";

$EdgeDecayTolerance::usage =
"$EdgeDecayTolerance is the fraction of the peak below which both ends of the
reconstructed signal must fall. Otherwise \[Psi] halves the oversampling factor and
rebuilds, down to q = 1.";


(* ===== SPECTRAL FILTER ===== *)

Filterf::usage =
"Filterf[x, x0, w, q, s] is a smooth switch-on function: 0 for x <= x0, 1 for x >= x0 + w and
1/2 + 1/2 Tanh[s/\[Pi] (Tan[\[Pi] (x-x0)/(2w)] - q^2/Tan[\[Pi] (x-x0)/(2w)])] in between.";

FilterfSym::usage =
"FilterfSym[x, x0, w, q, s, range] is the symmetric window built from Filterf: it rises on
(x0, x0+w), equals 1 on [x0+w, x0+w+range] and falls back to 0 on (x0+w+range, x0+2w+range).";

FinalFilterSym::usage =
"FinalFilterSym[x, \[Omega]cut] is the window FilterfSym on [-\[Omega]cut, \[Omega]cut] with q = 1/2 and s = 4:
it vanishes at \[PlusMinus]\[Omega]cut and reaches 1 at x = 0.";

FinalFilter::usage =
"FinalFilter[x, \[Omega]m, \[Omega]p] is FinalFilterSym centred on the band [\[Omega]m, \[Omega]p]. \[Psi] multiplies the
regular spectrum by FinalFilter[\[Omega], \[Omega]-, \[Omega]+] before the inverse transform, so that the
truncated spectrum goes smoothly to zero at the ends of the band.";

FilterDFT::usage =
"FilterDFT[data, filter, \[Omega]m, \[Omega]p] multiplies the values of the {\[Omega], value} pairs of data by
filter[\[Omega], \[Omega]m, \[Omega]p]; for instance FilterDFT[data, FinalFilter, \[Omega]m, \[Omega]p].";


(* ===== WAVEFORM ===== *)

\[Psi]::usage =
"\[Psi][l, m, ecc, part, orbit, \[CapitalDelta]\[Omega]] returns the master function \[Psi]_lm(u) per unit mass
ratio (u = t - x at infinity, v = t + x at the horizon, x the tortoise coordinate) as a function, obtained by
inverse transformation of the Fourier modes; the regular spectrum is
multiplied by FinalFilter on [\[Omega]-, \[Omega]+] before the transform. m may be negative.
\[Psi][l, m, ecc, part, orbit, \[CapitalDelta]\[Omega], N] sets the truncation order N of DataModes
(default Automatic: 21 homoclinic, 12 plunge); \[Psi][l, m, ecc, part, orbit, \[CapitalDelta]\[Omega], N, \[Sigma]]
is the same as the option \"Sigma\" -> \[Sigma].
Option \"Sigma\" -> \[Sigma] sets the stiffness of the regularising tanh(\[Sigma] u) (default
Automatic: 1/20 plunge, 1/100 homoclinic). The result does not depend on \[Sigma] analytically.
Outside the window of the inverse transform (see TimeWindow) the regular part Psi_reg is 0 and only
the analytic terms remain. Memoised.";

TimeWindowInfo::usage =
"TimeWindowInfo[l, m, ecc, part, orbit, \[CapitalDelta]\[Omega], N] returns the record of the inverse
transform built by \[Psi]: \"Domain\", \"T\", \"tf\", \"Oversampling\" (final q), \"Converged\",
\"MaximalWindow\" (True if the widening reached q = 1) and \"EdgeLevel\". Builds \[Psi] if needed.";

TimeWindow::usage =
"TimeWindow[l, m, ecc, part, orbit, \[CapitalDelta]\[Omega], N] returns {umin, umax}, the window actually
built by \[Psi] (built if needed). Warns if the widening reached q = 1 and the signal has still not
decayed at the ends.
TimeWindow[orbit, \[CapitalDelta]\[Omega]] returns the widest window the step \[CapitalDelta]\[Omega] allows, of length
T = 2\[Pi]/\[CapitalDelta]\[Omega] and ending at tf of Eq. (86); the window actually built is never longer.";

PredictedTimeWindow::usage =
"PredictedTimeWindow[l, m, ecc, part, orbit, \[CapitalDelta]\[Omega], N] estimates the window without
building \[Psi] (default oversampling, no widening). Never longer than the real window.";

ClearPsiCache::usage =
"ClearPsiCache[] clears the memoised waveforms and their window records.";

\[Psi]PerMassRatioRadial::usage =
"\[Psi]PerMassRatioRadial[l, m, ecc, sr, part, orbit, \[CapitalDelta]\[Omega], N] returns \[Psi](t_p(r)) as a function of the
radius r of the particle on the radial branch sr (Indeterminate outside the window). N is optional, as in \[Psi].";

\[Psi]PerMassRatioRadialDEPHASED::usage =
"\[Psi]PerMassRatioRadialDEPHASED[l, m, ecc, sr, part, orbit, \[CapitalDelta]\[Omega], N] returns
Exp[i m \[Phi]_p(r)] \[Psi](t_p(r)), i.e. \[Psi]PerMassRatioRadial stripped of the orbital phase.";


(* ===== STRAIN ===== *)

Dl::usage = "Dl[l] returns D_l = (l-1) l (l+1) (l+2).";

StrainFactor::usage =
"StrainFactor[l, m, part] returns the factor c with h_lm/\[Epsilon] = c \[Psi]_lm (Paper II, Sec. II):
Sqrt[D_l]/2 for even l+m; -i Sqrt[D_l]/2 (part \"In\", infinity) or +i Sqrt[D_l]/2
(part \"Up\", horizon) for odd l+m.";

StrainPerMassRatio::usage =
"StrainPerMassRatio[l, m, ecc, part, orbit, \[CapitalDelta]\[Omega], N] returns h_lm(u)/\[Epsilon] =
StrainFactor[l, m, part] \[Psi]_lm(u), with the convention h = h_+ - i h_x. m may be negative.";

StrainPerMassRatioRadial::usage =
"StrainPerMassRatioRadial[l, m, ecc, sr, part, orbit, \[CapitalDelta]\[Omega], N] returns h_lm/\[Epsilon] as a
function of the radius of the particle on the branch sr (N optional).";


(* ===== MESSAGES ===== *)

DataModes::maxn =
"N > 21: the whole content of the file is kept, without truncation.";
DataModes::nofile =
"No mode file for l=`1`, part=`2`, e=`3`, orbit=`4`. Paths tried: `5`.";
DataModes::nom =
"File `1` does not contain the mode m=`2`.";
DataModes::step =
"\[CapitalDelta]\[Omega]=`1` is not an integer multiple of the native step `2` of file `3`. The data can
only be downsampled by an integer factor: the \[Omega] grid must stay evenly spaced.
Choose \[CapitalDelta]\[Omega] in `2` * {1, 2, 3, ...}.";
\[Psi]::arg =
"\[Psi] requires part = \"In\" or \"Up\", orbit = \"plunge\" or \"homoclinic\" and m != 0.";
TimeWindowInfo::norecord =
"\[Psi][`1`, `2`, `3`, ..., `4`, `5`] was built but left no window record. \
DataReader`ClearPsiCache[] clears the cache.";
TimeWindow::maxwindow =
"The window for l=`1`, m=`2`, e=`3`, \[CapitalDelta]\[Omega]=`4`, N=`5` is the widest the widening builds \
(q = 1, T = `6`). The reconstructed signal is still at `7` of its peak at the ends of it.";


(* ::Chapter:: *)
(*Loading the dependencies*)


$DataReaderDirectory =
	Which[
		StringQ[$InputFileName] && $InputFileName =!= "", DirectoryName[$InputFileName],
		True, Directory[]
	];

Block[{$Path = Prepend[$Path, $DataReaderDirectory]},
	Get[FileNameJoin[{$DataReaderDirectory, "HSCSolverHomogeneousRWZ.wl"}]];
	Needs["Geodesics`"];
];


(* ::Chapter:: *)
(*Implementation*)


Begin["`Private`"]


(* ::Section:: *)
(*Defaults*)


(* Truncation order N of Eq. (84) and stiffness sigma of the tanh, per orbit (Paper II, Sec. V). *)
defaultOrder["homoclinic"] = 21;
defaultOrder["plunge"] = 12;
defaultOrder[_] = 21;

resolveOrder[Automatic, orbit_] := defaultOrder[orbit];
resolveOrder[n_, _] := n;

defaultSigma["homoclinic"] = 1/100;
defaultSigma["plunge"] = 1/20;

resolveSigma[Automatic, orbit_] := defaultSigma[orbit];
resolveSigma[s_, _] := s;

(* Window end tf as a function of the window length T (Eq. 86). *)
windowEnd["homoclinic"] = Function[T, T/2];
windowEnd["plunge"] = Function[T, Max[T/10, 120]];

(* Drops memoised values (literal-argument rules) but keeps the pattern definitions. *)
clearMemo[f_Symbol] := DownValues[f] = Select[DownValues[f], ! FreeQ[#, Pattern] &];


(* ::Section:: *)
(*Fourier data*)


(* ::Subsection:: *)
(*File lookup*)


(* ::Text:: *)
(*Files are <root>/mode<l><suffix>/Modes<part><l>e0<10^5 e><Critical|Homo>.csv, with columns e, l, m, omega, ReC, ImC, where ReC + i ImC = i alpha(omega)/(omega - m Omega_star). The native step is 1/2000; Delta omega must be an integer multiple of it.*)


$DataModesDirectoryOrder = {""};


(* The read cache and the memoised waveforms depend on the root: both are cleared. *)
SetDataDirectory[dir_String] := (
	$DataReaderDirectory = dir;
	clearMemo[DataModesNative];
	clearMemo[nativeStepOfFile];
	ClearPsiCache[];
	$DataReaderDirectory
);


eccTag[ecc_] := "e0" <> ToString[Round[10^5 ecc]];


dataModesFileNames[l_, part_, ecc_, orbit_] :=
	Switch[orbit,
		"plunge", {"Modes" <> part <> ToString[l] <> eccTag[ecc] <> "Critical.csv"},
		"homoclinic", {"Modes" <> part <> ToString[l] <> eccTag[ecc] <> "Homo.csv"},
		_, {}
	];


dataModesDirectories[l_, orbit_] := Module[{root},
	root = Switch[orbit,
		"plunge", "Freq_data_critical",
		"homoclinic", "Freq_data_homoclinic",
		_, Return[{}]
	];
	FileNameJoin[{$DataReaderDirectory, root, "mode" <> ToString[l] <> #}] & /@ $DataModesDirectoryOrder
];


dataModesCandidates[l_, part_, ecc_, orbit_] :=
	Select[
		Flatten@Outer[FileNameJoin[{#1, #2}] &,
			dataModesDirectories[l, orbit],
			dataModesFileNames[l, part, ecc, orbit]],
		FileExistsQ
	];


(* Native step of a file, read from its first three lines only. *)
nativeStepOfFile[file_] := nativeStepOfFile[file] =
	Module[{stream, lines, \[Omega]},
		stream = OpenRead[file];
		lines = ReadList[stream, "String", 3];
		Close[stream];
		If[Length[lines] < 3, Return[$Failed]];
		\[Omega] = ToExpression[StringReplace[StringSplit[#, ","][[4]], "\"" -> ""], InputForm] & /@ lines[[2 ;; 3]];
		Abs[\[Omega][[2]] - \[Omega][[1]]]
	];


DataModesFile[l_, part_, ecc_, orbit_] :=
	SelectFirst[dataModesCandidates[l, part, ecc, orbit], True &, $Failed];

DataModesFile[l_, part_, ecc_, orbit_, \[CapitalDelta]\[Omega]_] := Module[{candidates, compatible},
	candidates = dataModesCandidates[l, part, ecc, orbit];
	If[candidates === {}, Return[$Failed]];
	compatible = Select[candidates,
		With[{s = nativeStepOfFile[#]}, s =!= $Failed && IntegerQ[\[CapitalDelta]\[Omega]/s] && \[CapitalDelta]\[Omega]/s >= 1] &];
	If[compatible =!= {}, First[compatible], First[candidates]]
];


AvailableEccentricities[l_, part_, orbit_] := Module[{pattern, files, tags},
	pattern = "Modes" <> part <> ToString[l] <> "e0*" <> If[orbit === "plunge", "Critical", "Homo"] <> "*.csv";
	files = FileNameTake /@ Flatten[FileNames[pattern, #] & /@ dataModesDirectories[l, orbit]];
	tags = StringCases[files, "e0" ~~ d : DigitCharacter .. ~~ (("Critical" | "Homo") ~~ ___) :> d];
	Union[ToExpression[#]/10^5 & /@ Flatten[tags]]
];


noFileMessage[l_, part_, ecc_, orbit_] :=
	Message[DataModes::nofile, l, part, ecc, orbit,
		Flatten@Outer[FileNameJoin[{#1, #2}] &, dataModesDirectories[l, orbit],
			dataModesFileNames[l, part, ecc, orbit]]];


(* ::Subsection:: *)
(*Reading*)


(* Reads and parses one mode of a CSV file on its native grid; memoised on (file, m). *)
DataModesNative[file_String, m_] := DataModesNative[file, m] =
	Module[{data, headers, rows, posM, posOmega, posReC, posImC, selected, \[Omega]Vals, re, im},
		data = Import[file, "CSV"];
		headers = First[data];
		rows = Rest[data];

		posM = First@FirstPosition[headers, "m"];
		posOmega = First@FirstPosition[headers, "omega"];
		posReC = First@FirstPosition[headers, "ReC"];
		posImC = First@FirstPosition[headers, "ImC"];

		selected = Select[rows, #[[posM]] == m &];
		If[selected === {},
			Message[DataModes::nom, file, m];
			Return[$Failed]
		];

		\[Omega]Vals = ToExpression[#, InputForm] & /@ selected[[All, posOmega]];
		re = ToExpression[#, InputForm] & /@ selected[[All, posReC]];
		im = ToExpression[#, InputForm] & /@ selected[[All, posImC]];

		Association[
			"File" -> file,
			"NativeStep" -> Abs[\[Omega]Vals[[2]] - \[Omega]Vals[[1]]],
			"Omega" -> \[Omega]Vals,
			"Values" -> re + I im
		]
	];


DataModesInfo[l_, m_, ecc_, part_, orbit_] := Module[{file, native},
	file = DataModesFile[l, part, ecc, orbit];
	If[file === $Failed, noFileMessage[l, part, ecc, orbit]; Return[$Failed]];
	native = DataModesNative[file, m];
	If[native === $Failed, Return[$Failed]];
	Association[
		"File" -> native["File"],
		"NativeStep" -> native["NativeStep"],
		"OmegaRange" -> {First[native["Omega"]], Last[native["Omega"]]},
		"Points" -> Length[native["Omega"]]
	]
];


(* Whole file, downsampled to the step Delta omega. The omega = 0 sample is not computed
   (the Wronskian diverges there) and is set to zero; non-numeric entries are dropped. *)
DataModesRaw[l_, m_, ecc_, part_, orbit_, \[CapitalDelta]\[Omega]_] := Module[{file, native, \[Omega]Vals, vals, step},
	file = DataModesFile[l, part, ecc, orbit, \[CapitalDelta]\[Omega]];
	If[file === $Failed, noFileMessage[l, part, ecc, orbit]; Return[$Failed]];

	native = DataModesNative[file, m];
	If[native === $Failed, Return[$Failed]];

	step = \[CapitalDelta]\[Omega]/native["NativeStep"];
	If[! IntegerQ[step] || step < 1,
		Message[DataModes::step, \[CapitalDelta]\[Omega], native["NativeStep"], file];
		Return[$Failed]
	];

	\[Omega]Vals = native["Omega"];
	vals = native["Values"];
	Select[
		Table[{\[Omega]Vals[[i]], If[\[Omega]Vals[[i]] == 0, 0, vals[[i]]]}, {i, 1, Length[\[Omega]Vals], step}],
		NumericQ[#[[2]]] &]
];


(* ::Subsection:: *)
(*Truncation*)


DataModes[l_, m_, ecc_, part_, orbit_, \[CapitalDelta]\[Omega]_, norder_ : Automatic] := Module[
	{modes, n, rs, threshold, above},

	If[! MemberQ[{"plunge", "homoclinic"}, orbit], Return[$Failed]];
	rs = (6 + 2 ecc)/(1 + ecc);
	n = resolveOrder[norder, orbit];

	modes = DataModesRaw[l, m, ecc, part, orbit, \[CapitalDelta]\[Omega]];
	If[modes === $Failed, Return[$Failed]];

	(* Keep [omega_-, omega_+]: from the first to the last frequency at which |alpha| exceeds
	   |alpha(m Omega_star)| 10^-N. alpha is recovered from the stored i alpha/(omega - m Omega_star). *)
	If[n > 21,
		Message[DataModes::maxn],
		threshold = AlphaStarMemo[l, m, ecc, part, orbit]/10^n;
		above = Flatten@Position[modes, {\[Omega]_, v_} /; Abs[v (\[Omega] - m rs^(-3/2))] > threshold, {1}, Heads -> False];
		modes = If[above === {}, {}, modes[[First[above] ;; Last[above]]]]
	];

	Association["e" -> ecc, "l" -> l, "m" -> m, "FourierModes" -> modes]
];


(* |alpha_star|, reference amplitude of the truncation (memoised: coeffstar solves ODEs). *)
AlphaStarMemo[l_, m_, ecc_, part_, orbit_] := AlphaStarMemo[l, m, ecc, part, orbit] =
	Abs[First[coeffstar[l, Abs[m], (6 + 2 ecc)/(1 + ecc), part, orbit]]];


(* ::Section:: *)
(*Kernels (Eq. 34)*)


(* K = A X/f - B d/dr[X/f] at r = rp, with f = 1 - 2/r and d/dr[X/f] = X' r/(r-2) - 2 X/(r-2)^2.
   X and dX are functions of r (not rescaled). *)
kernel[A_, B_, rp_, X_, dX_] := Module[{x = X[rp], dx = dX[rp]},
	rp/(rp - 2) x A + (-dx rp/(rp - 2) + 2 x/(rp - 2)^2) B
];

KOddIn[l_, m_, rs_, w_, rp_, sr_, X_, dX_] := kernel[Aodd[l, m, rs, rp, sr], Bodd[l, m, rs, rp], rp, X, dX];
KEvenIn[l_, m_, rs_, w_, rp_, sr_, X_, dX_] := kernel[Aeven[l, m, rs, rp, sr], Beven[l, m, rs, rp], rp, X, dX];
KOddUp[l_, m_, rs_, w_, rp_, sr_, X_, dX_] := kernel[Aodd[l, m, rs, rp, sr], Bodd[l, m, rs, rp], rp, X, dX];
KEvenUp[l_, m_, rs_, w_, rp_, sr_, X_, dX_] := kernel[Aeven[l, m, rs, rp, sr], Beven[l, m, rs, rp], rp, X, dX];


(* ::Section:: *)
(*Residue at the circular frequency*)


(* Kernels at omega_star = |m| Omega_star, at the double root rp = r_star, on both branches.
   The homogeneous solutions are integrated from the horizon out to r = 6 (In) or from
   infinity in to r = 4 (Up), which covers every r_star in (4, 6).
   alpha_star (Eq. 62): homoclinic  1/W [K2 e^(-i m phi0+) - K1 e^(-i m phi0-)],
                        plunge     -1/W K1 e^(-i m phi0),
   where phi0[rs, 1, "homoclinic"] = phi0- (past end) and phi0[rs, -1, "homoclinic"] = phi0+. *)
coeffstar[l_, m_, rs_, part_, orbit_] := coeffstar[l, m, rs, part, orbit] = Module[
	{\[Omega]s, invWs, solver, kern, X, dX, Ks1, Ks2, \[Alpha]s},

	\[Omega]s = Abs[m] \[CapitalOmega]p[rs, rs];
	invWs = OneOver2iwAinDataFunction[l][\[Omega]s];

	{solver, kern} = Switch[{part, EvenQ[l + Abs[m]]},
		{"In", True}, {ZsolverIn[l, N[\[Omega]s, 30], 6], KEvenIn},
		{"In", False}, {RWsolverIn[l, N[\[Omega]s, 30], 6], KOddIn},
		{"Up", True}, {ZsolverUp[l, N[\[Omega]s, 30], 4], KEvenUp},
		{"Up", False}, {RWsolverUp[l, N[\[Omega]s, 30], 4], KOddUp}
	];
	{X, dX} = solver[[1 ;; 2]];

	Ks1 = kern[l, Abs[m], rs, \[Omega]s, rs, 1, X, dX];
	Ks2 = If[orbit == "homoclinic", kern[l, Abs[m], rs, \[Omega]s, rs, -1, X, dX], Ks1];

	\[Alpha]s = If[orbit == "homoclinic",
		invWs (-Ks1 Exp[-I Abs[m] \[Phi]0[rs, 1, orbit]] + Ks2 Exp[-I Abs[m] \[Phi]0[rs, -1, orbit]]),
		-Ks1 invWs Exp[-I Abs[m] \[Phi]0[rs, 1, orbit]]
	];

	{\[Alpha]s, Ks1, Ks2, invWs}
];


(* ::Section:: *)
(*Fourier transforms*)


$DefaultOversampling = 4;
$EdgeDecayTolerance = 10^-7;


(* Time grid of Eq. (85), shared by InverseDFT, \[Psi] and the window functions. *)
timeGrid[\[Omega]i_, \[Omega]f_, npts_, q_] := Module[{dtDFT, dtNyquist, dt},
	dtDFT = (2 \[Pi])/(\[Omega]f - \[Omega]i);
	dtNyquist = \[Pi]/Max[Abs[\[Omega]i], Abs[\[Omega]f]];
	dt = Min[dtDFT, dtNyquist/q];
	Association["dt" -> dt, "T" -> (npts - 1) dt, "Oversampling" -> dtDFT/dt]
];

(* True if both ends are below tol * peak. *)
edgesDecayed[vals_, tol_] := Module[{peak = Max[Abs[vals]]},
	peak == 0 || (Abs[First[vals]] < tol peak && Abs[Last[vals]] < tol peak)
];

(* Largest end value relative to the peak. *)
edgeLevel[vals_] := Module[{peak = Max[Abs[vals]]},
	If[peak == 0, 0., N[Max[Abs[First[vals]], Abs[Last[vals]]]/peak]]
];


InverseDFT[Freqdata_, \[Omega]i_, \[Omega]f_, tf_, q_ : Automatic] := Module[
	{\[Omega]Shift, tShift, ift, n, \[CapitalOmega], T, a, b, ti, grid, qEff},
	\[CapitalOmega] = \[Omega]f - \[Omega]i;
	n = Length[Freqdata];
	qEff = If[q === Automatic, $DefaultOversampling, q];
	grid = timeGrid[\[Omega]i, \[Omega]f, n, qEff];

	(* The omega grid is exact; T and ti are numericised to avoid exact Exp tables. *)
	T = N[grid["T"]];
	ti = N[tf] - T;

	\[Omega]Shift = Table[Exp[-I ti \[CapitalOmega] (k - 1)/(n - 1)], {k, 1, n}];
	tShift = Table[Exp[-I \[Omega]i T (k - 1)/(n - 1)], {k, 1, n}];
	a = 1;
	b = n/(2 \[Pi] (n - 1)^2) \[CapitalOmega] T;
	ift = n/(n - 1) \[CapitalOmega]/(2 \[Pi]) Exp[-I \[Omega]i ti] tShift Fourier[Freqdata \[Omega]Shift, FourierParameters -> {-a, -b}];

	Table[{ti + (k - 1)/(n - 1) T, ift[[k]]}, {k, 1, n}]
];


(* Inverse transform with widening: halves q until the edges decay or q = 1. *)
buildIFT[spectrum_, \[Omega]val_, tfRule_, q0_ : Automatic, tol_ : Automatic] := Module[
	{\[Omega]i = \[Omega]val[[1]], \[Omega]f = \[Omega]val[[-1]], n = Length[spectrum], q, grid, tf, ift, ok, tolEff, guard = 0},
	q = If[q0 === Automatic, $DefaultOversampling, q0];
	tolEff = If[tol === Automatic, $EdgeDecayTolerance, tol];
	While[True,
		grid = timeGrid[\[Omega]i, \[Omega]f, n, q];
		tf = tfRule[grid["T"]];
		ift = InverseDFT[spectrum, \[Omega]i, \[Omega]f, tf, q];
		ok = edgesDecayed[ift[[All, 2]], tolEff];
		guard++;
		If[ok || q <= 1 || guard > 12, Break[]];
		q = q/2
	];
	Association["Data" -> ift, "Oversampling" -> q, "T" -> grid["T"], "tf" -> tf,
		"Domain" -> {tf - grid["T"], tf}, "Converged" -> ok,
		"MaximalWindow" -> TrueQ[q <= 1],
		"EdgeLevel" -> edgeLevel[ift[[All, 2]]]]
];


DFT[Timedata_, ti_, tf_, \[Omega]f_] := Module[{\[Omega]Shift, tShift, dft, n, \[CapitalOmega], T, a, b, \[Delta]\[Omega], \[Delta]t, \[Omega]i},
	T = tf - ti;
	n = Length[Timedata];
	\[Delta]t = T/(n - 1);
	\[Delta]\[Omega] = (2 \[Pi])/((n - 1) \[Delta]t);
	\[CapitalOmega] = (n - 1) \[Delta]\[Omega];
	\[Omega]i = \[Omega]f - \[CapitalOmega];

	\[Omega]Shift = Table[Exp[I ti \[CapitalOmega] (k - 1)/(n - 1)], {k, 1, n}];
	tShift = Table[Exp[I \[Omega]i T (k - 1)/(n - 1)], {k, 1, n}];
	a = -1;
	b = n/(2 \[Pi] (n - 1)^2) \[CapitalOmega] T;
	dft = n/(n - 1) T Exp[I \[Omega]i ti] \[Omega]Shift Fourier[Timedata tShift, FourierParameters -> {a, b}];
	Table[{\[Omega]i + (k - 1)/(n - 1) \[CapitalOmega], dft[[k]]}, {k, 1, n}]
];


(* ::Section:: *)
(*Spectral filter*)


(* Working precision of the filter values (the frequency grid is exact). *)
filterPrecision = 30;

Filterf[x_, x0_, w_, q_, s_] := Which[
	x <= x0, 0,
	x0 < x && x < x0 + w, 1/2 + 1/2 N[Tanh[s/\[Pi] (Tan[\[Pi]/(2 w) (x - x0)] - q^2/Tan[\[Pi]/(2 w) (x - x0)])], filterPrecision],
	x >= x0 + w, 1
];

FilterfSym[x_, x0_, w_, q_, s_, range_] := Which[
	x <= x0, 0,
	x0 < x && x < x0 + w, Filterf[x, x0, w, q, s],
	x >= x0 + w && x < x0 + w + range, 1,
	x >= x0 + w + range && x < x0 + 2 w + range, Filterf[2 w + range - x + 2 x0, x0, w, q, s],
	x >= x0 + 2 w + range, 0
];

(* Window on [-omegacut, omegacut]: rise over the whole half-band (w = omegacut), so range = 0. *)
FinalFilterSym[x_, \[Omega]cut_] := Module[{x0, w, q, s, range},
	x0 = -\[Omega]cut;
	w = \[Omega]cut;
	q = 1/2;
	s = 4;
	range = 2 (-x0 - w);
	FilterfSym[x, x0, w, q, s, range]
];

FinalFilter[x_, \[Omega]m_, \[Omega]p_] := Module[{middle = (\[Omega]m + \[Omega]p)/2},
	FinalFilterSym[x - middle, \[Omega]p - middle]
];

FilterDFT[data_, filter_, \[Omega]m_, \[Omega]p_] := Module[{\[Omega]s = data[[All, 1]], vals = data[[All, 2]]},
	Transpose[{\[Omega]s, (filter[#, \[Omega]m, \[Omega]p] & /@ \[Omega]s) vals}]
];


(* ::Section:: *)
(*Waveform \[Psi]_lm(u)*)


Options[\[Psi]] = {"Sigma" -> Automatic};

\[Psi][l_, m_, ecc_, part_, orbit_, \[CapitalDelta]\[Omega]_, norder : Except[_Rule | _RuleDelayed] : Automatic, opts : OptionsPattern[]] :=
	psiMemo[l, m, ecc, part, orbit, \[CapitalDelta]\[Omega], resolveOrder[norder, orbit], resolveSigma[OptionValue["Sigma"], orbit]];

(* Positional form of the option "Sigma": \[Psi][l, m, ecc, part, orbit, dw, N, sigma]. *)
\[Psi][l_, m_, ecc_, part_, orbit_, \[CapitalDelta]\[Omega]_, norder_, sigma_?NumericQ] :=
	psiMemo[l, m, ecc, part, orbit, \[CapitalDelta]\[Omega], resolveOrder[norder, orbit], sigma];


(* Window records of the transforms built by psiMemo, keyed on {l, m, ecc, part, orbit, dw, N}
   (the last sigma used wins). Kept when the package is reloaded, like the memo. *)
If[! AssociationQ[$psiRecord], $psiRecord = Association[]];


(* Pieces of the waveform of a mode m > 0: samples of Psi_reg (Eq. 65) and the constants of the
   analytic terms of Eq. (66), Psi = Psi_reg + (a tanh(sigma u) + c) e^(-i omega_star u). Memoised. *)
psiParts[l_, m_?Positive, ecc_, part_, orbit_, \[CapitalDelta]\[Omega]_, n_, \[Sigma]_] :=
	psiParts[l, m, ecc, part, orbit, \[CapitalDelta]\[Omega], n, \[Sigma]] = Module[
		{rs, \[Omega]s, modes, \[Omega]val, spectrum, \[Alpha]s, Ks1, Ks2, invWs, g, regspectrum, built, endpoint},

		If[! MemberQ[{"In", "Up"}, part] || ! MemberQ[{"plunge", "homoclinic"}, orbit],
			Message[\[Psi]::arg]; Return[$Failed]];

		rs = (6 + 2 ecc)/(1 + ecc);
		modes = DataModes[l, m, ecc, part, orbit, \[CapitalDelta]\[Omega], n];
		If[modes === $Failed, Return[$Failed]];
		\[Omega]val = modes["FourierModes"][[All, 1]];
		spectrum = modes["FourierModes"][[All, 2]];   (* i alpha(omega)/(omega - m Omega_star) *)

		{\[Alpha]s, Ks1, Ks2, invWs} = coeffstar[l, m, rs, part, orbit];
		\[Omega]s = m \[CapitalOmega]p[rs, rs];

		(* Regular spectrum: the pole is removed with the Fourier transform
		   of alpha_star/2 tanh(sigma u) e^(-i omega_star u). *)
		g = Function[w, (I \[Pi] \[Alpha]s)/(2 \[Sigma] Sinh[\[Pi]/(2 \[Sigma]) (w - \[Omega]s)])];
		(* For very small sigma (e.g. 1/1000), g falls below 10^-300 far from omega_star and its
		   conversion to machine numbers reports General::munfl; the result is exact to machine precision. *)
		regspectrum = Quiet[N[spectrum - g[\[Omega]val]], General::munfl];

		(* Smooth spectral window: the truncated spectrum goes to zero at the ends of [omega_-, omega_+]. *)
		regspectrum = N[FilterDFT[Transpose[{\[Omega]val, regspectrum}], FinalFilter, \[Omega]val[[1]], \[Omega]val[[-1]]]][[All, 2]];

		
		built = buildIFT[regspectrum, \[Omega]val, windowEnd[orbit]];

		(* Coefficient c of e^(-i omega_star u) besides the tanh term.
		   homoclinic: (K1 e^(-i m phi0-) + K2 e^(-i m phi0+))/(2W); plunge: K1 e^(-i m phi0)/(2W) = -alpha_star/2. *)
		endpoint = invWs/2 If[orbit == "homoclinic",
			Ks1 Exp[-I m \[Phi]0[rs, 1, orbit]] + Ks2 Exp[-I m \[Phi]0[rs, -1, orbit]],
			Ks1 Exp[-I m \[Phi]0[rs, 1, orbit]]
		];

		<|"Data" -> built["Data"], "Record" -> KeyDrop[built, "Data"],
		  "a" -> \[Alpha]s/2, "c" -> endpoint, "omega" -> \[Omega]s, "sigma" -> \[Sigma]|>
	];


(* Psi_reg as a function, zero outside the window of the transform. *)
regularPart[data_] := Module[{f = Interpolation[data, Method -> "Hermite", InterpolationOrder -> 6], dom},
	dom = f["Domain"][[1]];
	With[{g = f, u1 = dom[[1]], u2 = dom[[2]]}, Function[u, If[u > u2 || u < u1, 0, g[u]]]]
];


psiMemo[l_, m_?Positive, ecc_, part_, orbit_, \[CapitalDelta]\[Omega]_, n_, \[Sigma]_] :=
	psiMemo[l, m, ecc, part, orbit, \[CapitalDelta]\[Omega], n, \[Sigma]] = Module[
		{p = psiParts[l, m, ecc, part, orbit, \[CapitalDelta]\[Omega], n, \[Sigma]]},
		If[p === $Failed, Return[$Failed]];
		$psiRecord[{l, m, ecc, part, orbit, \[CapitalDelta]\[Omega], n}] = p["Record"];
		With[{f = regularPart[p["Data"]], a = p["a"], c = p["c"], ws = p["omega"], s = p["sigma"]},
			Function[u, f[u] + (a Tanh[s u] + c) Exp[-I ws u]]]
	];

(* Negative m: Psi_{l,-m} = (-1)^m conj(Psi_{l,|m|}), which gives h_{l,-m} = (-1)^l conj(h_{l,|m|}).
   Built from the conjugated samples (not as Conjugate[f[u]]), so that it can be differentiated. *)
psiMemo[l_, m_?Negative, ecc_, part_, orbit_, \[CapitalDelta]\[Omega]_, n_, \[Sigma]_] :=
	psiMemo[l, m, ecc, part, orbit, \[CapitalDelta]\[Omega], n, \[Sigma]] = Module[
		{p = psiParts[l, -m, ecc, part, orbit, \[CapitalDelta]\[Omega], n, \[Sigma]]},
		If[p === $Failed, Return[$Failed]];
		$psiRecord[{l, m, ecc, part, orbit, \[CapitalDelta]\[Omega], n}] = p["Record"];
		With[{f = regularPart[Transpose[{p["Data"][[All, 1]], Conjugate[p["Data"][[All, 2]]]}]],
				a = Conjugate[p["a"]], c = Conjugate[p["c"]], ws = p["omega"], s = p["sigma"], sgn = (-1)^m},
			Function[u, sgn (f[u] + (a Tanh[s u] + c) Exp[I ws u])]]
	];

psiMemo[l_, 0, ___] := (Message[\[Psi]::arg]; $Failed);


(* Memo and window records are always cleared together. *)
ClearPsiCache[] := (clearMemo[psiMemo]; clearMemo[psiParts]; $psiRecord = Association[];);


(* ::Section:: *)
(*Time window*)


TimeWindowInfo[l_, m_, ecc_, part_, orbit_, \[CapitalDelta]\[Omega]_, norder_ : Automatic] := Module[
	{n = resolveOrder[norder, orbit], key},
	key = {l, m, ecc, part, orbit, \[CapitalDelta]\[Omega], n};
	If[! KeyExistsQ[$psiRecord, key],
		If[\[Psi][l, m, ecc, part, orbit, \[CapitalDelta]\[Omega], n] === $Failed, Return[$Failed]]
	];
	If[! KeyExistsQ[$psiRecord, key],
		Message[TimeWindowInfo::norecord, l, m, ecc, \[CapitalDelta]\[Omega], n];
		Return[$Failed]
	];
	(* Key[] is required: a bare list key would be mapped over. *)
	Lookup[$psiRecord, Key[key], $Failed]
];


TimeWindow[l_, m_, ecc_, part_, orbit_, \[CapitalDelta]\[Omega]_, norder_ : Automatic] := Module[
	{info = TimeWindowInfo[l, m, ecc, part, orbit, \[CapitalDelta]\[Omega], norder]},
	If[info === $Failed, Return[$Failed]];
	If[TrueQ[info["MaximalWindow"]] && ! TrueQ[info["Converged"]],
		Message[TimeWindow::maxwindow, l, m, ecc, \[CapitalDelta]\[Omega], resolveOrder[norder, orbit],
			N[info["T"]], ScientificForm[info["EdgeLevel"], 2]]
	];
	info["Domain"]
];


PredictedTimeWindow[l_, m_, ecc_, part_, orbit_, \[CapitalDelta]\[Omega]_, norder_ : Automatic] := Module[
	{modes, \[Omega]val, grid, tf},
	modes = DataModes[l, Abs[m], ecc, part, orbit, \[CapitalDelta]\[Omega], norder];
	If[modes === $Failed, Return[$Failed]];
	\[Omega]val = modes["FourierModes"][[All, 1]];
	If[Length[\[Omega]val] < 2, Return[$Failed]];
	grid = timeGrid[\[Omega]val[[1]], \[Omega]val[[-1]], Length[\[Omega]val], $DefaultOversampling];
	tf = windowEnd[orbit][grid["T"]];
	{tf - grid["T"], tf}
];


(* Widest window allowed by dw, dt = 2 Pi/(omega_f - omega_i): T = 2 Pi/dw. *)
TimeWindow[orbit_, \[CapitalDelta]\[Omega]_] := Module[{T = 2 \[Pi]/\[CapitalDelta]\[Omega], tf},
	If[! MemberQ[{"plunge", "homoclinic"}, orbit], Return[$Failed]];
	tf = windowEnd[orbit][T];
	{tf - T, tf}
];


(* ::Section:: *)
(*Strain*)


Dl[l_] := (l - 1) l (l + 1) (l + 2);

(* h = epsilon Sqrt[D]/2 [Psi^e -+ i Psi^o], minus at infinity (u), plus at the horizon (v). *)
StrainFactor[l_, m_, part_] := Sqrt[Dl[l]]/2 If[EvenQ[l + m], 1, If[part === "Up", I, -I]];

StrainPerMassRatio[l_, m_, ecc_, part_, orbit_, \[CapitalDelta]\[Omega]_, norder_ : Automatic] := Module[{psi},
	psi = \[Psi][l, m, ecc, part, orbit, \[CapitalDelta]\[Omega], norder];
	If[psi === $Failed, Return[$Failed]];
	With[{f = psi, c = StrainFactor[l, m, part]}, Function[u, c f[u]]]
];


(* ::Section:: *)
(*Functions of the radius of the particle*)


(* phase[r] f(t_p(r)), Indeterminate outside the window. *)
radialWrapper[fOfT_, rs_, sr_, {tmin_, tmax_}, phase_] :=
	Function[r, Module[{t = N[tp[r, rs, sr], 60]},
		If[t < tmin || t > tmax, Indeterminate, phase[r] fOfT[t]]
	]];

\[Psi]PerMassRatioRadial[l_, m_, ecc_, sr_, part_, orbit_, \[CapitalDelta]\[Omega]_, norder_ : Automatic] := Module[{f, rs},
	f = \[Psi][l, m, ecc, part, orbit, \[CapitalDelta]\[Omega], norder];
	If[f === $Failed, Return[$Failed]];
	rs = (6 + 2 ecc)/(1 + ecc);
	radialWrapper[f, rs, sr, TimeWindow[l, m, ecc, part, orbit, \[CapitalDelta]\[Omega], norder], Function[r, 1]]
];

\[Psi]PerMassRatioRadialDEPHASED[l_, m_, ecc_, sr_, part_, orbit_, \[CapitalDelta]\[Omega]_, norder_ : Automatic] := Module[{f, rs},
	f = \[Psi][l, m, ecc, part, orbit, \[CapitalDelta]\[Omega], norder];
	If[f === $Failed, Return[$Failed]];
	rs = (6 + 2 ecc)/(1 + ecc);
	radialWrapper[f, rs, sr, TimeWindow[l, m, ecc, part, orbit, \[CapitalDelta]\[Omega], norder],
		Function[r, Exp[I m N[\[Phi]p[r, rs, sr], 60]]]]
];

StrainPerMassRatioRadial[l_, m_, ecc_, sr_, part_, orbit_, \[CapitalDelta]\[Omega]_, norder_ : Automatic] := Module[{h, rs},
	h = StrainPerMassRatio[l, m, ecc, part, orbit, \[CapitalDelta]\[Omega], norder];
	If[h === $Failed, Return[$Failed]];
	rs = (6 + 2 ecc)/(1 + ecc);
	radialWrapper[h, rs, sr, TimeWindow[l, m, ecc, part, orbit, \[CapitalDelta]\[Omega], norder], Function[r, 1]]
];


End[]
EndPackage[]
