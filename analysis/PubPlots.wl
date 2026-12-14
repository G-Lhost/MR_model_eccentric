(* ::Package:: *)

BeginPackage["PubPlots`"]


(* ::Title:: *)
(*Publication-quality plots and their export to PDF / EPS / PNG / SVG*)


(* ::Text:: *)
(*Load with Needs["PubPlots`"] (file on $Path). Optional: MaTeX (github.com/szhorvat/MaTeX) for LaTeX labels; otherwise plain Times.*)
(*Figures are exported to $PubFigureDirectory (<this dir>/figures) by default.*)


(* ::Chapter:: *)
(*Begin package*)


(* === Public interface === *)


(* ===== PLOTTING FUNCTIONS ===== *)

PubPlot::usage =
  "PubPlot[expr, {x, xmin, xmax}, opts] plots expr(x), or a list of \
expressions {expr1, expr2, ...} to overlay several curves, in a \
publication style (thin frame, LaTeX labels through MaTeX when \
available). Returns the graphic; use \"FileBaseName\" -> \"name\" to \
export it automatically (\"ExportResolution\" -> 800 for bitmaps; see also PubExport). \
Vertical markers: \"Markers\" (see PubMarkerOptions).";

PubLogPlot::usage =
  "PubLogPlot[expr, {x, xmin, xmax}, opts] is PubPlot with a logarithmic \
y axis.";

PubLogLogPlot::usage =
  "PubLogLogPlot[expr, {x, xmin, xmax}, opts] is PubPlot with logarithmic \
x and y axes.";

PubParametricPlot::usage =
  "PubParametricPlot[{fx, fy}, {t, tmin, tmax}, opts] plots a parametric \
curve (or a list {{fx1,fy1}, {fx2,fy2}, ...} for several curves) in the \
publication style.";

PubListPlot::usage =
  "PubListPlot[data, opts] plots discrete points or series ({y1,y2,...} \
or {{x1,y1},{x2,y2},...}, possibly a list of several such series) in the \
publication style.\n\
Specific options:\n\
  \"Scale\" -> \"Linear\" (default), \"Log\" (log y), \"LogLog\", or \
\"LogLinear\" (log x).\n\
  \"ScaleFactor\" -> 1: multiplies every y-value by this factor before plotting, so e.g. \
\"ScaleFactor\" -> 1000 turns ticks like 0.003, 0.002, ... into 3, 2, ....\n\
  \"ScaleLabelPosition\" -> \"Top\" (default): shows the inverse factor \"\\times 10^{-k}\" \
above the y-axis, matplotlib-offset-text style; \
\"ScaleLabelPosition\" -> \"YLabel\" folds it into the y-axis label instead.";

PubMultiPlot::usage =
  "PubMultiPlot[{{expr1,{var,min1,max1}}, {expr2,{var,min2,max2},style2}, \
...}, opts] combines several curve segments (same variable, different \
ranges, independent styles) into a single graphic, like a hand-written \
Show of several Plot calls. Each segment is {expr, {var,min,max}}, or \
{expr, {var,min,max}, style} to impose the style. Combine with \
\"ReferenceLines\" and \"Annotations\" for transition lines and labels.";


(* ===== EXPORT ===== *)

PubExport::usage =
  "PubExport[graphic, \"baseName\", opts] exports any Mathematica \
graphic, not necessarily produced by this package, to PDF/EPS/PNG/SVG. \
Options: \"ExportFormats\" -> {\"pdf\"}, \"ExportResolution\" -> 300, \
\"Directory\" -> Automatic (meaning $PubFigureDirectory).";


(* ===== LAYOUT AND LEGENDS ===== *)

PubPresets::usage =
  "PubPresets is an Association giving, for each preset (\"Single\", \
\"Double\", \"Square\", \"Slide\"), the image width (in points, \
1 pt = 1/72 in), the default aspect ratio, and the matching font sizes.
Overriding \"ImageWidth\" rescales the preset font sizes by the same \
ratio (clipped to [0.5, 3]). An explicit \"FontSize\" / \"TickFontSize\" / \
\"LegendFontSize\" is never rescaled.";

PubLegendOptions::usage =
  "Legend sizing is controlled by four options, shared by every PubPlot* \
function:\n\
  \"LegendFontSize\" -> Automatic | size. Automatic takes the preset value \
(22 pt in every preset) scaled to the \
actual \"ImageWidth\". An explicit size wins and is used as given.\n\
  \"LegendMarkerSize\" -> Automatic | size. Length of the line sample; \
Automatic means 3 times the legend font size.\n\
  \"LegendPos\" -> Right (default, outside the frame) | Below | Top | \
{x, y} scaled coordinates for an inset. Below suits narrow figures.\n\
  \"LegendColumns\" -> Automatic | n: entries laid out in n columns.";


PubMarkerOptions::usage =
  "Vertical markers with labels (e.g. lambda_# and lambda_LR, u_# and u_LR), for PubPlot, \
PubLogPlot, PubLogLogPlot, PubParametricPlot, PubListPlot, PubMultiPlot and PubWaveformPlot:\n\
  \"Markers\" -> {} | {x0, ...} | {{x0, \"label\"}, ...} | {{x0, \"label\", style}, ...}: \
LaTeX labels; markers outside the x range are skipped; on a log x axis give x0 itself;\n\
  \"MarkerStyle\" -> directive of the lines;\n\
  \"MarkerLabelPosition\" -> 0.93: height of the labels in the frame (scaled), None: no label;\n\
  \"MarkerLabelMagnification\" -> Automatic (that is \"AnnotationMagnification\").";


PubColorFunction::usage =
  "PubColorFunction[name] returns the colour function x -> colour (0 <= x <= 1) of a gradient: \
the matplotlib maps \"Inferno\", \"Magma\", \"Plasma\", \"Viridis\", or any ColorData gradient. \
\"ColorScheme\" accepts the same names, and {name, {xmin, xmax}} to choose the part of the \
gradient used (default {0, 0.85} for the matplotlib maps, whose last colours are too pale on \
white, {0, 1} otherwise).";

PubTickOptions::usage =
  "Tick labels typeset with MaTeX, for PubPlot, PubLogPlot, PubLogLogPlot, PubParametricPlot, \
PubListPlot, PubMultiPlot and PubWaveformPlot:\n\
  \"TeXTicks\" -> False (default) | True: LaTeX tick labels with minor ticks (decades on log axes);\n\
  \"XTicks\", \"YTicks\" -> Automatic | {{x0, \"LaTeX\"}, ...}: explicit major ticks, e.g. \
{{Pi, \"\\\\pi\"}, {2 Pi, \"2\\\\pi\"}} (on a log axis give x0 itself).";

PubTable::usage =
  "PubTable[data, opts] typesets a table with MaTeX: data is a matrix of numbers, LaTeX \
strings or Missing[] (shown as a dash). Options: \"ColumnLabels\" -> None | {\"LaTeX\", ...}, \
\"RowLabels\" -> None | {...}, \"Corner\" -> \"\" (above the row labels), \"FontSize\" -> 14, \
\"Digits\" -> 6 (significant digits), \"FileBaseName\" -> None and the export options of PubExport.";


(* ===== OUTPUT DIRECTORY ===== *)

$PubPlotsDirectory::usage =
  "$PubPlotsDirectory is the directory containing PubPlots.wl.";

$PubFigureDirectory::usage =
  "$PubFigureDirectory is where figures exported with \
\"Directory\" -> Automatic are written. Defaults to <PubPlots.wl \
directory>/figures, created on first use. Change it with SetFigureDirectory.";

SetFigureDirectory::usage =
  "SetFigureDirectory[dir] sets $PubFigureDirectory, the common output \
directory for exported figures.";


(* ===== (l,m) MODE FIGURES ===== *)

ModeLabel::usage =
  "ModeLabel[l, m] returns the LaTeX string \"_{lm}\", and \
ModeLabel[l, m, \"\\\\Psi^\\\\infty\"] returns \
\"\\\\Psi^\\\\infty_{lm}\", ready to pass as \"YLabel\". \
Negative m is rendered \"{l,-m}\" to stay readable.";

PubWaveformPlot::usage =
  "PubWaveformPlot[h, {umin, umax}, opts] plots the waveform h(u) in the \
publication style. h is a FUNCTION of time (for instance the output of \
DataReader`\[Psi] or of StrainPerMassRatio).\n\
Specific options:\n\
  \"Mode\" -> {l, m}: labels the axes and the legend automatically;\n\
  \"Part\" -> \"In\" (default, \\Psi^{\\infty}) or \"Up\" (\\Psi^{\\mathcal{H}}): \
sets the default symbol;\n\
  \"Symbol\" -> Automatic: LaTeX symbol of the quantity; overrides \"Part\";\n\
  \"Components\" -> {\"Re\"}: any of {\"Re\", \"Im\", \"Abs\", \"NegAbs\"}, \
one curve each; \"Abs\" with \"NegAbs\" draws the envelope;\n\
  \"EccentricityLabel\" -> e: appends \"e = ...\" to the legend;\n\
  \"ScaleFactor\" -> 1: plots s*h(u) instead of h(u); keeps the tick numbers short, e.g. \
\"ScaleFactor\" -> 1000 turns ticks like 0.003, 0.002, ... into 3, 2, ....\n\
  \"ScaleLabelPosition\" -> \"Top\" (default): shows the inverse factor \"\\times 10^{-k}\" \
above the y-axis, matplotlib-style, instead of folding \"10^k\\,\" into the y-axis/legend label; \
\"ScaleLabelPosition\" -> \"YLabel\" folds the factor into the y-axis/legend label instead.\n\
The default x label is (u-u_{LR})/M ((v-v_{LR})/M for \"Up\"), the time origin of the plunge \
data; set \"XLabel\" for the homoclinic orbit (u = 0 at apoapsis) or a composite waveform.\n\
All the common PubPlot options (export, sizes, colours) still apply.";

PubSpectrumPlot::usage =
  "PubSpectrumPlot[modes, opts] plots the modulus of a spectrum on a \
logarithmic scale, from a list of {\[Omega], complex value} pairs such as \
DataModes[...][\"FourierModes\"] (which holds i \[Alpha](\[Omega])/(\[Omega] - m \[CapitalOmega]s)). \
With \"ResidueFactor\" -> m \[CapitalOmega]s it plots |\[Alpha](\[Omega])|, as in Paper II, Figs. 2-4.\n\
Specific options:\n\
  \"Mode\" -> {l, m} for the labels;\n\
  \"Part\" -> \"In\" (default, \[Alpha]^{\\infty}) or \"Up\" (\[Alpha]^{\\mathcal{H}}), and \
\"Symbol\" -> Automatic to override it (the y-axis label is |\[Alpha]| with or without \"ResidueFactor\");\n\
  \"ResidueFactor\" -> None (default) | \[Omega]s: plots |(\[Omega] - \[Omega]s) C(\[Omega])| to remove the pole \
(\[Omega]s = m \[CapitalOmega]s);\n\
  \"OmegaRange\" -> All: restricts the \[Omega] interval plotted.\n\
The default x label is \\omega.";

PubSpectrumPhasePlot::usage =
  "PubSpectrumPhasePlot[modes, opts] plots a phase against \[Omega], from a list of \
{\[Omega], complex value} pairs such as DataModes[...][\"FourierModes\"], which holds \
C(\[Omega]) = i \[Alpha](\[Omega])/(\[Omega] - m \[CapitalOmega]s):\n\
  without \"ResidueFactor\", the phase of C(\[Omega]), which jumps by \[Pi] at \[Omega] = m \[CapitalOmega]s;\n\
  with \"ResidueFactor\" -> m \[CapitalOmega]s, the phase of (\[Omega] - m \[CapitalOmega]s) C(\[Omega]) = \
i \[Alpha](\[Omega]), that is arg \[Alpha](\[Omega]) + \[Pi]/2 (modulo 2\[Pi]), smooth across m \[CapitalOmega]s.\n\
The default y-axis label is arg(\[Alpha]) in both cases; set \"YLabel\" to match the quantity plotted. \
The default x label is \\omega M.\n\
Same options as PubSpectrumPlot, plus \"Unwrap\" -> True (default: continuous phase from its value at \
\[Omega]min) | False (principal value in (-\[Pi], \[Pi]]).";

PubModeGrid::usage =
  "PubModeGrid[panels, opts] assembles a list of graphics (or a list of \
lists, to impose the rows) into a uniform multi-panel figure ready for a \
journal.\n\
Specific options: \"Columns\" -> 2 (default) | n, \"PanelLabels\" -> None (default) | {\"(a)\", ...} | \
Automatic (alphabetical labelling), \"Spacings\" -> Scaled[0.02] (default).\n\
Export (\"FileBaseName\", \"ExportFormats\") works as for the other \
functions of the package.";


(* ::Chapter:: *)
(*Begin private*)


Begin["`Private`"]


(* ::Section:: *)
(*Setup*)


(* ::Subsection:: *)
(*MaTeX detection*)


PubPlot::noMaTeX =
  "The MaTeX package is not installed: labels will be rendered in a \
plain font, without LaTeX typesetting. See \
https://github.com/szhorvat/MaTeX to install it.";

$UseMaTeX = Quiet[Check[Needs["MaTeX`"]; True, False]];
If[! TrueQ[$UseMaTeX], Message[PubPlot::noMaTeX]];


(* ::Subsection:: *)
(*Output directory*)


$PubPlotsDirectory =
  Which[
    StringQ[$InputFileName] && $InputFileName =!= "", DirectoryName[$InputFileName],
    True, Directory[]
  ];

(* Common output directory for "Directory" -> Automatic. *)
$PubFigureDirectory = FileNameJoin[{$PubPlotsDirectory, "figures"}];

SetFigureDirectory[dir_String] := ($PubFigureDirectory = dir);

ensureDirectory[dir_] := (
  If[StringQ[dir] && ! DirectoryQ[dir], Quiet@CreateDirectory[dir, CreateIntermediateDirectories -> True]];
  dir);


(* ::Section:: *)
(*Labels and legends*)


makeLabel[text_String, fs_: 16] :=
  If[TrueQ[$UseMaTeX],
    MaTeX`MaTeX[text, FontSize -> fs],
    Style[text, FontFamily -> "Times", FontSize -> fs]
  ];
makeLabel[text_, fs_: 22] := text; (* already a graphic or styled text *)

annotationLabel[text_String, mag_] :=
  If[TrueQ[$UseMaTeX],
    MaTeX`MaTeX[text, Magnification -> mag],
    Style[text, FontFamily -> "Times", Magnification -> mag]
  ];
annotationLabel[text_, mag_] := text;



(* ::Subsection:: *)
(*LaTeX numbers and ticks*)


(* d significant digits, no trailing dot *)
numString[y_, d_] := StringReplace[ToString[NumberForm[y, d]], RegularExpression["\\.$"] -> ""];

(* LaTeX string of a number: decimals for 10^-3 <= |x| < 10^5, else m \times 10^k *)
texNumber[x_, d_ : 6] := Module[{y = N[x], k, m},
  Which[
   y == 0, "0",
   IntegerQ[x] && Abs[x] < 10^6, ToString[x],
   10^-3 <= Abs[y] < 10^5, numString[y, d],
   True, k = Floor[Log10[Abs[y]]]; m = y/10.^k;
    If[Abs[Abs[m] - 1] < 10^-10, If[m > 0, "", "-"] <> "10^{" <> ToString[k] <> "}",
     numString[m, d] <> "\\times 10^{" <> ToString[k] <> "}"]]];

majorLen = {0.012, 0}; minorLen = {0.006, 0};

(* nice major ticks with LaTeX labels, 4 minor ticks between them; ticks up to 2% outside the
   data range stay inside the padded frame (Plot does not sample the exact end points) *)
linearTicks[{a_, b_}, fs_] := Module[{tol = 0.02 (b - a), maj, d, minor},
  maj = Select[FindDivisions[{a, b}, 6], a - tol <= # <= b + tol &];
  d = If[Length[maj] > 1, (maj[[2]] - maj[[1]])/5, 0];
  minor = If[d == 0, {}, Select[Complement[Range[Ceiling[a/d] d, Floor[b/d] d, d], maj],
     a - tol <= # <= b + tol &]];
  Join[{#, makeLabel[texNumber[#], fs], majorLen} & /@ maj, {#, "", minorLen} & /@ minor]];

(* log axis in plot coordinates (natural logarithms): decades 10^k, minor ticks j 10^k *)
logTicks[{a_, b_}, fs_] := Module[{k1 = Ceiling[(a - 0.02 (b - a))/Log[10.]],
    k2 = Floor[(b + 0.02 (b - a))/Log[10.]], step, minor},
  If[k1 > k2, Return[Automatic]];
  step = Max[1, Ceiling[(k2 - k1 + 1)/7]];
  minor = If[k2 - k1 > 6, {},
    Select[Flatten[Table[Log[j 10.^k], {k, k1 - 1, k2}, {j, 2, 9}]], a <= # <= b &]];
  Join[{# Log[10.], If[Mod[# - k1, step] == 0, makeLabel["10^{" <> ToString[#] <> "}", fs], ""],
       majorLen} & /@ Range[k1, k2], {#, "", minorLen} & /@ minor]];

customTicks[spec_List, fs_, xf_] := {xf[N[#[[1]]]], makeLabel[#[[2]], fs], majorLen} & /@ spec;

(* {FrameTicks -> ...} when "TeXTicks" -> True or explicit "XTicks"/"YTicks", else {} *)
ticksOption[getOpt_, xR_, yR_, {xlog_, ylog_}, fs_] := Module[{tex = TrueQ[getOpt["TeXTicks"]],
    xs = getOpt["XTicks"], ys = getOpt["YTicks"], xt, yt, mirror},
  If[! tex && ! ListQ[xs] && ! ListQ[ys], Return[{}]];
  xt = Which[ListQ[xs], customTicks[xs, fs, If[xlog, Log, Identity]],
    tex, If[xlog, logTicks[xR, fs], linearTicks[xR, fs]], True, Automatic];
  yt = Which[ListQ[ys], customTicks[ys, fs, If[ylog, Log, Identity]],
    tex, If[ylog, logTicks[yR, fs], linearTicks[yR, fs]], True, Automatic];
  mirror[t_] := If[ListQ[t], {#[[1]], "", #[[3]]} & /@ t, t];
  {FrameTicks -> {{yt, mirror[yt]}, {xt, mirror[xt]}}}];


buildLegend[None, _] := None;
buildLegend[s_String, fs_] := {makeLabel[s, fs]};
buildLegend[l_List, fs_] := makeLabel[#, fs] & /@ l;

(* Legend line sample scales with the legend font size. *)
resolveMarkerSize[Automatic, lfs_] := 3 lfs;
resolveMarkerSize[s_, _] := s;

(* Legends are attached with Legended (Show ignores PlotLegends). *)
attachLegend[gr_, None, _, _, _, ___] := gr;
attachLegend[gr_, legend_List, styles_, pos_, markerSize_, ncol_ : Automatic] :=
  Legended[gr, Placed[LineLegend[
      If[Head[styles] === List, Take[styles, UpTo[Length[legend]]], {styles}],
      legend,
      LegendMarkerSize -> markerSize,
      Sequence @@ If[IntegerQ[ncol] && ncol > 0, {LegendLayout -> {"Column", ncol}}, {}]], pos]];


(* ::Section:: *)
(*Layout presets*)


(* ::Text:: *)
(*A preset carries the physical width, the default aspect ratio and the font sizes.*)


PubPresets = <|
  "Single" -> <|"Width" -> 3.4*72, "AspectRatio" -> 1/GoldenRatio,
                "FontSize" -> 22, "TickFontSize" -> 22, "LegendFontSize" -> 22|>,
  "Double" -> <|"Width" -> 7*72, "AspectRatio" -> 1/GoldenRatio,
                "FontSize" -> 22, "TickFontSize" -> 22, "LegendFontSize" -> 22|>,
  "Square" -> <|"Width" -> 3.4*72, "AspectRatio" -> 1,
                "FontSize" -> 22, "TickFontSize" -> 22, "LegendFontSize" -> 22|>,
  "Slide" -> <|"Width" -> 10*72, "AspectRatio" -> 3/4,
                "FontSize" -> 22, "TickFontSize" -> 22, "LegendFontSize" -> 22|>
|>;

resolveWidth[Automatic, preset_String] := PubPresets[preset]["Width"];
resolveWidth[w_, _] := w;

resolveAspect[Automatic, preset_String] := PubPresets[preset]["AspectRatio"];
resolveAspect[a_, _] := a;

(* Font sizes scale with ImageWidth / preset width, clipped to [0.5, 3]. *)
fontScale[Automatic, _] := 1;
fontScale[w_?NumericQ, preset_String] := Clip[w/PubPresets[preset]["Width"], {0.5, 3.}];
fontScale[_, _] := 1;

(* Explicit font sizes are never rescaled. *)
resolveFont[Automatic, preset_String, key_String, scale_ : 1] :=
  PubPresets[preset][key] scale;
resolveFont[s_, _, _, _ : 1] := s;


(* ::Section:: *)
(*Curve styles*)


(* ::Subsection:: *)
(*Line width*)


(* Relative (Thickness, scales with ImageSize) or absolute (AbsoluteThickness, in points). *)
resolveThickness["Absolute", t_] := AbsoluteThickness[t];
resolveThickness[_, t_] := Thickness[t]; (* "Relative" is the default *)


(* ::Subsection:: *)
(*Colours and dashing*)


(* ::Text:: *)
(*  "ColorScheme" -> None: all black, distinguished by dash patterns (print-safe);*)
(*  "ColorScheme" -> "Name": sampled from the named gradient, solid lines;*)
(*  "Colors" -> {c1, c2, ...}: these colours, cycled, solid lines.*)
(*"Dashing" -> None | Automatic | {patterns} is set independently of the colours.*)


$dashPatterns = {
  Dashing[{}],
  Dashing[{0.03, 0.015}],
  Dashing[{0.008, 0.008}],
  Dashing[{0.03, 0.01, 0.005, 0.01}],
  Dashing[{0.001, 0.008}]
};

cycle[list_List, n_Integer] :=
  Table[list[[Mod[i - 1, Length[list]] + 1]], {i, n}];

resolveColors[Automatic, None, n_] := ConstantArray[Black, n];
resolveColors[Automatic, scheme_String, n_] := sampleScheme[scheme, defaultColorRange[scheme], n];
resolveColors[Automatic, {scheme_String, {a_?NumericQ, b_?NumericQ}}, n_] := sampleScheme[scheme, {a, b}, n];

(* perceptually uniform matplotlib maps (matplotlib 3.10, 17 equally spaced stops, linear blend) *)
$matplotlibMaps = <|
  "Inferno" -> {RGBColor[0.0015, 0.0005, 0.0139], RGBColor[0.0423, 0.0281, 0.1411], RGBColor[0.1293, 0.0473, 0.2908], RGBColor[0.2383, 0.0366, 0.3964], RGBColor[0.3415, 0.0623, 0.4294], RGBColor[0.4412, 0.0993, 0.4316], RGBColor[0.5409, 0.1347, 0.4151], RGBColor[0.6401, 0.1714, 0.3811], RGBColor[0.7357, 0.2159, 0.3302], RGBColor[0.8224, 0.2752, 0.2661], RGBColor[0.8943, 0.3534, 0.1936], RGBColor[0.9470, 0.4492, 0.1153], RGBColor[0.9784, 0.5579, 0.0349], RGBColor[0.9879, 0.6753, 0.0653], RGBColor[0.9746, 0.7977, 0.2063], RGBColor[0.9476, 0.9174, 0.4107], RGBColor[0.9884, 0.9984, 0.6449]},
  "Magma" -> {RGBColor[0.0015, 0.0005, 0.0139], RGBColor[0.0396, 0.0311, 0.1335], RGBColor[0.1131, 0.0655, 0.2768], RGBColor[0.2117, 0.0620, 0.4186], RGBColor[0.3167, 0.0717, 0.4854], RGBColor[0.4147, 0.1104, 0.5047], RGBColor[0.5128, 0.1482, 0.5076], RGBColor[0.6136, 0.1818, 0.4985], RGBColor[0.7164, 0.2150, 0.4753], RGBColor[0.8169, 0.2559, 0.4365], RGBColor[0.9043, 0.3196, 0.3881], RGBColor[0.9609, 0.4183, 0.3596], RGBColor[0.9867, 0.5356, 0.3822], RGBColor[0.9961, 0.6537, 0.4462], RGBColor[0.9969, 0.7696, 0.5349], RGBColor[0.9924, 0.8843, 0.6401], RGBColor[0.9871, 0.9914, 0.7495]},
  "Plasma" -> {RGBColor[0.0504, 0.0298, 0.5280], RGBColor[0.1934, 0.0184, 0.5903], RGBColor[0.2999, 0.0096, 0.6316], RGBColor[0.3994, 0.0009, 0.6561], RGBColor[0.4949, 0.0120, 0.6579], RGBColor[0.5844, 0.0686, 0.6328], RGBColor[0.6651, 0.1386, 0.5856], RGBColor[0.7360, 0.2094, 0.5279], RGBColor[0.7982, 0.2802, 0.4695], RGBColor[0.8533, 0.3516, 0.4137], RGBColor[0.9018, 0.4251, 0.3597], RGBColor[0.9426, 0.5026, 0.3058], RGBColor[0.9734, 0.5858, 0.2515], RGBColor[0.9914, 0.6754, 0.1985], RGBColor[0.9930, 0.7717, 0.1548], RGBColor[0.9744, 0.8746, 0.1441], RGBColor[0.9400, 0.9752, 0.1313]},
  "Viridis" -> {RGBColor[0.2670, 0.0049, 0.3294], RGBColor[0.2823, 0.0950, 0.4173], RGBColor[0.2788, 0.1755, 0.4834], RGBColor[0.2590, 0.2515, 0.5247], RGBColor[0.2297, 0.3224, 0.5457], RGBColor[0.1994, 0.3876, 0.5546], RGBColor[0.1727, 0.4488, 0.5579], RGBColor[0.1490, 0.5081, 0.5573], RGBColor[0.1276, 0.5669, 0.5506], RGBColor[0.1206, 0.6258, 0.5335], RGBColor[0.1579, 0.6838, 0.5017], RGBColor[0.2461, 0.7389, 0.4520], RGBColor[0.3692, 0.7889, 0.3829], RGBColor[0.5160, 0.8312, 0.2943], RGBColor[0.6785, 0.8637, 0.1895], RGBColor[0.8456, 0.8873, 0.0997], RGBColor[0.9932, 0.9062, 0.1439]}|>;

PubColorFunction[name_String] := If[KeyExistsQ[$matplotlibMaps, name],
   With[{c = $matplotlibMaps[name]}, Blend[c, #] &], ColorData[name]];

defaultColorRange[name_] := If[KeyExistsQ[$matplotlibMaps, name], {0, 0.85}, {0, 1}];

sampleScheme[name_, {a_, b_}, n_] := With[{f = PubColorFunction[name]},
   f /@ If[n == 1, {a}, Subdivide[a, b, n - 1]]];
resolveColors[colors_List, _, n_] := cycle[colors, n];
resolveColors[color_, _, n_] := ConstantArray[color, n];

(* Automatic dashing only when all curves share one colour. *)
resolveDashing[Automatic, colorsAreDistinct_, n_] :=
  If[TrueQ[colorsAreDistinct], ConstantArray[Dashing[{}], n], cycle[$dashPatterns, n]];
resolveDashing[None, _, n_] := ConstantArray[Dashing[{}], n];
resolveDashing[patterns_List, _, n_] := cycle[patterns, n];

buildPlotStyles[n_Integer, colorSpec_, scheme_, dashSpec_, thicknessDirective_] :=
  Module[{colors, dashes, distinct},
    colors = resolveColors[colorSpec, scheme, n];
    distinct = Length[DeleteDuplicates[colors]] > 1;
    dashes = resolveDashing[dashSpec, distinct, n];
    MapThread[Directive[#1, thicknessDirective, #2] &, {colors, dashes}]
  ];

(* Short form: automatic colours and dashing. *)
buildPlotStyles[n_Integer, scheme_, thicknessDirective_] :=
  buildPlotStyles[n, Automatic, scheme, Automatic, thicknessDirective];


(* ::Section:: *)
(*Reference lines and annotations*)


(* ::Subsection:: *)
(*Reference lines*)


(* Entries: x0 or {"V", x0} (vertical), {"H", y0} (horizontal), optionally with a style as 3rd element. *)
refLineGraphic[x0_?NumericQ, xR_List, yR_List, defStyle_] :=
  Graphics[{defStyle, Line[{{x0, yR[[1]]}, {x0, yR[[2]]}}]}];
refLineGraphic[{"V", x0_?NumericQ}, xR_List, yR_List, defStyle_] :=
  Graphics[{defStyle, Line[{{x0, yR[[1]]}, {x0, yR[[2]]}}]}];
refLineGraphic[{"H", y0_?NumericQ}, xR_List, yR_List, defStyle_] :=
  Graphics[{defStyle, Line[{{xR[[1]], y0}, {xR[[2]], y0}}]}];
refLineGraphic[{"V", x0_?NumericQ, style_}, xR_List, yR_List, defStyle_] :=
  Graphics[{style, Line[{{x0, yR[[1]]}, {x0, yR[[2]]}}]}];
refLineGraphic[{"H", y0_?NumericQ, style_}, xR_List, yR_List, defStyle_] :=
  Graphics[{style, Line[{{xR[[1]], y0}, {xR[[2]], y0}}]}];

buildReferenceLines[{}, _, _, _] := {};
buildReferenceLines[lines_List, xR_List, yR_List, defStyle_] :=
  refLineGraphic[#, xR, yR, defStyle] & /@ lines;


(* ::Subsection:: *)
(*Annotations*)


(* Entries: {"LaTeX text", pos} or {"LaTeX text", pos, align}; pos = {x, y} (data), Scaled[{sx, sy}]
   (frame), or Offset[{dx, dy} (points), base] for a fine point-sized nudge from a data/frame pos. *)
annotationInset[{text_, pos : (_List | _Scaled | _Offset)}, mag_, bg_] :=
  Inset[Framed[annotationLabel[text, mag], Background -> bg,
    FrameStyle -> None, RoundingRadius -> 3], pos, Center];
annotationInset[{text_, pos : (_List | _Scaled | _Offset), align_}, mag_, bg_] :=
  Inset[Framed[annotationLabel[text, mag], Background -> bg,
    FrameStyle -> None, RoundingRadius -> 3], pos, align];

buildAnnotations[{}, _, _] := {};
buildAnnotations[annots_List, mag_, bg_] :=
  annotationInset[#, mag, bg] & /@ annots;


(* ::Subsection:: *)
(*Markers*)


(* Entries: x0, {x0, "label"} or {x0, "label", style}; a single {x0, "label"} is accepted. *)
markerSpec[x0_?NumericQ] := {x0, None, Automatic};
markerSpec[{x0_?NumericQ}] := {x0, None, Automatic};
markerSpec[{x0_?NumericQ, lab_}] := {x0, lab, Automatic};
markerSpec[{x0_?NumericQ, lab_, st_}] := {x0, lab, st};
markerSpec[_] := Nothing;

normalizeMarkers[m : {_?NumericQ, _String, ___}] := {m};
normalizeMarkers[m_List] := m;
normalizeMarkers[_] := {};

resolveMarkerMag[Automatic, annotMag_] := annotMag;
resolveMarkerMag[m_, _] := m;

(* {lines, label insets}; xf maps x0 to plot coordinates (Log on a log x axis). A marker within
   10^-4 of the x range is kept and clipped onto it (Plot does not sample the exact end points).
   Labels of markers closer than 6% of the x range are staggered downwards. *)
buildMarkers[markers_, xR_List, yR_List, defStyle_, pos_, mag_, bg_, xf_ : Identity] :=
  Module[{specs, lines, labelled, levels, lastX = -Infinity, lev = 0, dx,
      tol = 10^-4 (xR[[2]] - xR[[1]])},
    specs = SortBy[
      {Clip[#[[1]], xR], #[[2]], #[[3]]} & /@
       Select[{xf[#[[1]]], #[[2]], #[[3]]} & /@ (markerSpec /@ normalizeMarkers[markers]),
        xR[[1]] - tol <= #[[1]] <= xR[[2]] + tol &], First];
    lines = Graphics[{If[#[[3]] === Automatic, defStyle, #[[3]]],
        Line[{{#[[1]], yR[[1]]}, {#[[1]], yR[[2]]}}]}] & /@ specs;
    If[pos === None, Return[{lines, {}}, Module]];
    labelled = Select[specs, #[[2]] =!= None &];
    dx = 0.06 (xR[[2]] - xR[[1]]);
    levels = Table[lev = If[sp[[1]] - lastX < dx, lev + 1, 0]; lastX = sp[[1]]; lev,
      {sp, labelled}];
    {lines, MapThread[
      Inset[Framed[annotationLabel[#1[[2]], mag], Background -> bg, FrameStyle -> None,
          FrameMargins -> 1, RoundingRadius -> 2],
        {#1[[1]], yR[[1]] + (pos - 0.09 #2) (yR[[2]] - yR[[1]])}, Center] &,
      {labelled, levels}]}
  ];


(* ::Section:: *)
(*Export*)


PubExport::badfmt = "Format `1` not recognised. Supported: pdf, eps, png, svg.";

Options[PubExport] = {
  "ExportFormats" -> {"pdf"},
  "ExportResolution" -> 300,
  "Directory" -> Automatic
};

PubExport[gr_, baseName_String, opts : OptionsPattern[]] :=
  finalizeExport[
    gr, baseName,
    OptionValue["ExportFormats"],
    OptionValue["ExportResolution"],
    OptionValue["Directory"]
  ];

finalizeExport[gr_, baseName_, formats_, res_, directory_] :=
  Module[{dir, fmts, path},
    If[baseName === None || baseName === "", Return[Null]];
    dir = ensureDirectory[If[directory === Automatic, $PubFigureDirectory, directory]];
    path[ext_] := If[dir === None, baseName <> ext,
      FileNameJoin[{dir, baseName <> ext}]];
    fmts = If[Head[formats] === List, formats, {formats}];
    Do[
      Switch[ToLowerCase[fmt],
        "pdf", Export[path[".pdf"], gr, "AllowRasterization" -> False],
        "eps", Export[path[".eps"], gr],
        "png", Export[path[".png"], gr, ImageResolution -> res],
        "svg", Export[path[".svg"], gr],
        _, Message[PubExport::badfmt, fmt]
      ],
      {fmt, fmts}
    ];
    gr
  ];


(* ::Section:: *)
(*Plotting functions*)


(* ::Subsection:: *)
(*Common options*)


(* Options shared by every PubPlot* function. *)
$commonPubOptions = {
  "XLabel" -> "x",
  "YLabel" -> "y",
  "Legend" -> None,
  (* outside the frame, so it never overlaps the curve *)
  "LegendPos" -> Right,
  "LegendColumns" -> Automatic,
  "FontSize" -> Automatic,
  "LegendFontSize" -> Automatic,
  "TickFontSize" -> Automatic,
  "FontFamily" -> "Times",
  "LineThickness" -> 0.0022,
  "LineThicknessMode" -> "Relative",
  "FrameThickness" -> 0.002,
  "Preset" -> "Single",
  "ImageWidth" -> Automatic,
  "AspectRatio" -> Automatic,
  "PlotStyle" -> Automatic,
  "LegendMarkerSize" -> Automatic,
  "Colors" -> Automatic,
  "Dashing" -> Automatic,
  "ColorScheme" -> None,
  "Axes" -> False,
  "GridLines" -> None,
  "GridLinesStyle" -> Directive[GrayLevel[0.85], AbsoluteThickness[0.4]],
  "LabelStyle" -> None,
  "PerformanceGoal" -> Automatic,
  "ReferenceLines" -> {},
  "ReferenceLineStyle" -> Directive[Black, Dashed, AbsoluteThickness[1]],
  "Annotations" -> {},
  "AnnotationMagnification" -> 1.2,
  "AnnotationBackground" -> White,
  "Markers" -> {},
  "MarkerStyle" -> Directive[GrayLevel[0.35], Dashing[{0.012, 0.008}], AbsoluteThickness[0.8]],
  "MarkerLabelPosition" -> 0.93,
  "MarkerLabelMagnification" -> Automatic,
  "TeXTicks" -> False,
  "XTicks" -> Automatic,
  "YTicks" -> Automatic,
  "FileBaseName" -> None,
  "ExportFormats" -> {"pdf"},
  "ExportResolution" -> 800,
  "Directory" -> Automatic,
  "Background" -> White
};


(* ::Subsection:: *)
(*PubPlot, PubLogPlot, PubLogLogPlot*)


Options[PubPlot] = Join[$commonPubOptions,
  {PlotPoints -> 500, PlotRange -> All, PlotRangePadding -> Scaled[0.03]}];
Options[PubLogPlot] = Options[PubPlot];
Options[PubLogLogPlot] = Options[PubPlot];

iCurvePlot[plotFn_, expr_, {var_, min_, max_}, opts_List] :=
  Module[{exprs, n, style, dataPlot, xR, yR, refLines, epilogItems,
      gr, xLabel, yLabel, legend, getOpt, labelStyleOpt, perfGoalOpt,
      fs, tfs, lfs, sc, markerLines, markerLabels},
    getOpt[name_] := OptionValue[PubPlot, opts, name];

    sc = fontScale[getOpt["ImageWidth"], getOpt["Preset"]];
    fs = resolveFont[getOpt["FontSize"], getOpt["Preset"], "FontSize", sc];
    tfs = resolveFont[getOpt["TickFontSize"], getOpt["Preset"], "TickFontSize", sc];
    lfs = resolveFont[getOpt["LegendFontSize"], getOpt["Preset"], "LegendFontSize", sc];

    exprs = If[Head[expr] === List, expr, {expr}];
    n = Length[exprs];

    style = getOpt["PlotStyle"];
    If[style === Automatic,
      style = buildPlotStyles[n, getOpt["Colors"], getOpt["ColorScheme"],
        getOpt["Dashing"],
        resolveThickness[getOpt["LineThicknessMode"], getOpt["LineThickness"]]]];

    perfGoalOpt = If[getOpt["PerformanceGoal"] === Automatic, {},
      {PerformanceGoal -> getOpt["PerformanceGoal"]}];

    (* Plot is HoldAll: build the option list first, then Apply. *)
    dataPlot = plotFn @@ Join[
      {exprs, {var, min, max}},
      {PlotStyle -> style,
       PlotPoints -> getOpt[PlotPoints],
       PlotRange -> getOpt[PlotRange]},
      perfGoalOpt
    ];

    {xR, yR} = PlotRange[dataPlot];

    refLines = buildReferenceLines[getOpt["ReferenceLines"], xR, yR,
      getOpt["ReferenceLineStyle"]];
    {markerLines, markerLabels} = buildMarkers[getOpt["Markers"], xR, yR,
      getOpt["MarkerStyle"], getOpt["MarkerLabelPosition"],
      resolveMarkerMag[getOpt["MarkerLabelMagnification"], getOpt["AnnotationMagnification"]],
      getOpt["AnnotationBackground"], If[plotFn === LogLogPlot, Log, Identity]];
    epilogItems = Join[buildAnnotations[getOpt["Annotations"],
      getOpt["AnnotationMagnification"], getOpt["AnnotationBackground"]], markerLabels];

    xLabel = makeLabel[getOpt["XLabel"], fs];
    yLabel = makeLabel[getOpt["YLabel"], fs];
    legend = buildLegend[getOpt["Legend"], lfs];

    labelStyleOpt = If[getOpt["LabelStyle"] === None, {},
      {LabelStyle -> getOpt["LabelStyle"]}];

    gr = Show[dataPlot, refLines, markerLines,
      Frame -> True,
      Axes -> getOpt["Axes"],
      GridLines -> getOpt["GridLines"],
      GridLinesStyle -> getOpt["GridLinesStyle"],
      FrameLabel -> {xLabel, yLabel},
      FrameStyle -> Directive[Black, Thickness[getOpt["FrameThickness"]]],
      FrameTicksStyle -> Directive[Black,
        FontFamily -> getOpt["FontFamily"], FontSize -> tfs],
      PlotRangePadding -> getOpt[PlotRangePadding],
      PlotRange -> {xR, yR}, (* plot coordinates: logarithms on log axes *)
      AspectRatio -> resolveAspect[getOpt["AspectRatio"], getOpt["Preset"]],
      ImageSize -> resolveWidth[getOpt["ImageWidth"], getOpt["Preset"]],
      Background -> getOpt["Background"],
      Epilog -> epilogItems,
      Sequence @@ ticksOption[getOpt, xR, yR, {plotFn === LogLogPlot, MemberQ[{LogPlot, LogLogPlot}, plotFn]}, tfs],
      Sequence @@ labelStyleOpt
    ];

    gr = attachLegend[gr, legend, style, getOpt["LegendPos"],
      resolveMarkerSize[getOpt["LegendMarkerSize"], lfs], getOpt["LegendColumns"]];

    finalizeExport[gr, getOpt["FileBaseName"], getOpt["ExportFormats"],
      getOpt["ExportResolution"], getOpt["Directory"]];

    gr
  ];

PubPlot[expr_, range : {_, _, _}, opts : OptionsPattern[]] :=
  iCurvePlot[Plot, expr, range, {opts}];

PubLogPlot[expr_, range : {_, _, _}, opts : OptionsPattern[]] :=
  iCurvePlot[LogPlot, expr, range, {opts}];

PubLogLogPlot[expr_, range : {_, _, _}, opts : OptionsPattern[]] :=
  iCurvePlot[LogLogPlot, expr, range, {opts}];


(* ::Subsection:: *)
(*PubParametricPlot*)


Options[PubParametricPlot] = Join[$commonPubOptions,
  {PlotPoints -> 500, PlotRange -> All, PlotRangePadding -> Scaled[0.03]}];

PubParametricPlot[curve_, {var_, min_, max_}, opts : OptionsPattern[]] :=
  Module[{curves, n, style, dataPlot, xR, yR, refLines, epilogItems,
      gr, xLabel, yLabel, legend, getOpt, labelStyleOpt, perfGoalOpt,
      fs, tfs, lfs, sc, markerLines, markerLabels},
    getOpt[name_] := OptionValue[PubParametricPlot, {opts}, name];

    sc = fontScale[getOpt["ImageWidth"], getOpt["Preset"]];
    fs = resolveFont[getOpt["FontSize"], getOpt["Preset"], "FontSize", sc];
    tfs = resolveFont[getOpt["TickFontSize"], getOpt["Preset"], "TickFontSize", sc];
    lfs = resolveFont[getOpt["LegendFontSize"], getOpt["Preset"], "LegendFontSize", sc];

    curves = If[Head[First[curve]] === List, curve, {curve}];
    n = Length[curves];

    style = getOpt["PlotStyle"];
    If[style === Automatic,
      style = buildPlotStyles[n, getOpt["Colors"], getOpt["ColorScheme"],
        getOpt["Dashing"],
        resolveThickness[getOpt["LineThicknessMode"], getOpt["LineThickness"]]]];

    perfGoalOpt = If[getOpt["PerformanceGoal"] === Automatic, {},
      {PerformanceGoal -> getOpt["PerformanceGoal"]}];

    (* ParametricPlot is HoldAll: see iCurvePlot. *)
    dataPlot = ParametricPlot @@ Join[
      {curves, {var, min, max}},
      {PlotStyle -> style,
       PlotPoints -> getOpt[PlotPoints],
       PlotRange -> getOpt[PlotRange]},
      perfGoalOpt
    ];

    {xR, yR} = PlotRange[dataPlot];

    refLines = buildReferenceLines[getOpt["ReferenceLines"], xR, yR,
      getOpt["ReferenceLineStyle"]];
    {markerLines, markerLabels} = buildMarkers[getOpt["Markers"], xR, yR,
      getOpt["MarkerStyle"], getOpt["MarkerLabelPosition"],
      resolveMarkerMag[getOpt["MarkerLabelMagnification"], getOpt["AnnotationMagnification"]],
      getOpt["AnnotationBackground"], Identity];
    epilogItems = Join[buildAnnotations[getOpt["Annotations"],
      getOpt["AnnotationMagnification"], getOpt["AnnotationBackground"]], markerLabels];

    xLabel = makeLabel[getOpt["XLabel"], fs];
    yLabel = makeLabel[getOpt["YLabel"], fs];
    legend = buildLegend[getOpt["Legend"], lfs];

    labelStyleOpt = If[getOpt["LabelStyle"] === None, {},
      {LabelStyle -> getOpt["LabelStyle"]}];

    gr = Show[dataPlot, refLines, markerLines,
      Frame -> True,
      Axes -> getOpt["Axes"],
      GridLines -> getOpt["GridLines"],
      GridLinesStyle -> getOpt["GridLinesStyle"],
      FrameLabel -> {xLabel, yLabel},
      FrameStyle -> Directive[Black, Thickness[getOpt["FrameThickness"]]],
      FrameTicksStyle -> Directive[Black,
        FontFamily -> getOpt["FontFamily"], FontSize -> tfs],
      PlotRangePadding -> getOpt[PlotRangePadding],
      PlotRange -> {xR, yR}, (* plot coordinates: logarithms on log axes *)
      AspectRatio -> resolveAspect[getOpt["AspectRatio"], getOpt["Preset"]],
      ImageSize -> resolveWidth[getOpt["ImageWidth"], getOpt["Preset"]],
      Background -> getOpt["Background"],
      Epilog -> epilogItems,
      Sequence @@ ticksOption[getOpt, xR, yR, {False, False}, tfs],
      Sequence @@ labelStyleOpt
    ];

    gr = attachLegend[gr, legend, style, getOpt["LegendPos"],
      resolveMarkerSize[getOpt["LegendMarkerSize"], lfs], getOpt["LegendColumns"]];

    finalizeExport[gr, getOpt["FileBaseName"], getOpt["ExportFormats"],
      getOpt["ExportResolution"], getOpt["Directory"]];

    gr
  ];


(* ::Subsection:: *)
(*PubListPlot*)


(* Axis scaling for "Scale". *)
listPlotFunction["Linear"] := ListPlot;
listPlotFunction["Log"] := ListLogPlot;         (* log y, linear x *)
listPlotFunction["LogLog"] := ListLogLogPlot;
listPlotFunction["LogLinear"] := ListLogLinearPlot; (* linear y, log x *)
listPlotFunction[other_] := (Message[PubListPlot::badscale, other]; ListPlot);

PubListPlot::badscale =
  "\"Scale\" -> `1` is not one of \"Linear\", \"Log\", \"LogLog\", \
\"LogLinear\"; falling back to \"Linear\".";

Options[PubListPlot] = Join[$commonPubOptions,
  {"Joined" -> False, "PlotMarkers" -> Automatic, "Scale" -> "Linear",
   "ScaleFactor" -> 1, "ScaleLabelPosition" -> "Top",
   PlotRange -> All, PlotRangePadding -> Scaled[0.03]}];

(* Multiplies only the y-value of a {x,y} point or a bare y (index-plot) point by "ScaleFactor",
   so e.g. ticks like 0.003, 0.002, ... become 3, 2, ...; see scaleLabelPrefix/scaleOffsetText. *)
scaleYValue[scale_][{x_, y_}] := {x, scale*y};
scaleYValue[scale_][y_?NumericQ] := scale*y;

PubListPlot[data_, opts : OptionsPattern[]] :=
  Module[{datasets, n, style, dataPlot, xR, yR, refLines, epilogItems,
      gr, xLabel, yLabel, legend, getOpt, labelStyleOpt, fs, tfs, lfs, sc, plotFn,
      markerLines, markerLabels, scale, scalePos, yLabelText, annotationsRaw, needsTopFix},
    getOpt[name_] := OptionValue[PubListPlot, {opts}, name];

    sc = fontScale[getOpt["ImageWidth"], getOpt["Preset"]];
    fs = resolveFont[getOpt["FontSize"], getOpt["Preset"], "FontSize", sc];
    tfs = resolveFont[getOpt["TickFontSize"], getOpt["Preset"], "TickFontSize", sc];
    lfs = resolveFont[getOpt["LegendFontSize"], getOpt["Preset"], "LegendFontSize", sc];

    datasets = Which[
      MatchQ[data, {{_?NumericQ, _?NumericQ} ..}], {data},
      MatchQ[data, {_?NumericQ ..}], {data},
      True, data
    ];
    n = Length[datasets];

    scale = getOpt["ScaleFactor"];
    scalePos = getOpt["ScaleLabelPosition"];
    If[scale =!= 1, datasets = Map[scaleYValue[scale], #] & /@ datasets];
    needsTopFix = (scale =!= 1 && scalePos === "Top");

    style = getOpt["PlotStyle"];
    If[style === Automatic,
      style = buildPlotStyles[n, getOpt["Colors"], getOpt["ColorScheme"],
        getOpt["Dashing"],
        resolveThickness[getOpt["LineThicknessMode"], getOpt["LineThickness"]]]];

    xLabel = makeLabel[getOpt["XLabel"], fs];
    yLabelText = If[scale =!= 1 && scalePos === "YLabel",
      scaleLabelPrefix[scale] <> getOpt["YLabel"], getOpt["YLabel"]];
    yLabel = makeLabel[yLabelText, fs];
    legend = buildLegend[getOpt["Legend"], lfs];

    (* "ScaleLabelPosition" -> "Top": offset text above the y-axis (matplotlib-style), left-aligned
       with the frame's top-left corner; needs PlotRangeClipping -> False and extra top ImagePadding
       below, or it is silently cropped. *)
    annotationsRaw = getOpt["Annotations"];
    If[needsTopFix,
      annotationsRaw = Append[annotationsRaw,
        {scaleOffsetText[scale], Offset[{-1.4 tfs, -0.0 tfs}, Scaled[{0, 1}]], {Left, Bottom}}]];
    epilogItems = buildAnnotations[annotationsRaw,
      getOpt["AnnotationMagnification"], getOpt["AnnotationBackground"]];

    labelStyleOpt = If[getOpt["LabelStyle"] === None, {},
      {LabelStyle -> getOpt["LabelStyle"]}];

    (* Frame set here, not in a later Show, which would lose the log tick labels. *)
    plotFn = listPlotFunction[getOpt["Scale"]];
    dataPlot = plotFn[datasets,
      PlotStyle -> style,
      Joined -> getOpt["Joined"],
      PlotMarkers -> getOpt["PlotMarkers"],
      PlotRange -> getOpt[PlotRange],
      Frame -> True,
      Axes -> getOpt["Axes"],
      GridLines -> getOpt["GridLines"],
      GridLinesStyle -> getOpt["GridLinesStyle"],
      FrameLabel -> {xLabel, yLabel},
      FrameStyle -> Directive[Black, Thickness[getOpt["FrameThickness"]]],
      FrameTicksStyle -> Directive[Black,
        FontFamily -> getOpt["FontFamily"], FontSize -> tfs],
      PlotRangePadding -> getOpt[PlotRangePadding],
      AspectRatio -> resolveAspect[getOpt["AspectRatio"], getOpt["Preset"]],
      ImageSize -> resolveWidth[getOpt["ImageWidth"], getOpt["Preset"]],
      Background -> getOpt["Background"],
      Epilog -> epilogItems,
      Sequence @@ If[needsTopFix,
        {PlotRangeClipping -> False,
         ImagePadding -> {{Automatic, Automatic}, {Automatic, 2.2 tfs}}}, {}],
      Sequence @@ labelStyleOpt
    ];

    (* On a log axis, reference-line coordinates are logarithms. *)
    {xR, yR} = PlotRange[dataPlot];
    refLines = buildReferenceLines[getOpt["ReferenceLines"], xR, yR,
      getOpt["ReferenceLineStyle"]];
    {markerLines, markerLabels} = buildMarkers[getOpt["Markers"], xR, yR,
      getOpt["MarkerStyle"], getOpt["MarkerLabelPosition"],
      resolveMarkerMag[getOpt["MarkerLabelMagnification"], getOpt["AnnotationMagnification"]],
      getOpt["AnnotationBackground"], If[MemberQ[{"LogLog", "LogLinear"}, getOpt["Scale"]], Log, Identity]];

    gr = If[refLines === {} && markerLines === {}, dataPlot,
      Show[dataPlot, refLines, markerLines]];
    If[markerLabels =!= {}, gr = Show[gr, Epilog -> Join[epilogItems, markerLabels]]];
    gr = Show[gr, Sequence @@ ticksOption[getOpt, xR, yR,
       {MemberQ[{"LogLog", "LogLinear"}, getOpt["Scale"]], MemberQ[{"Log", "LogLog"}, getOpt["Scale"]]}, tfs]];

    gr = attachLegend[gr, legend, style, getOpt["LegendPos"],
      resolveMarkerSize[getOpt["LegendMarkerSize"], lfs], getOpt["LegendColumns"]];

    finalizeExport[gr, getOpt["FileBaseName"], getOpt["ExportFormats"],
      getOpt["ExportResolution"], getOpt["Directory"]];

    gr
  ];


(* ::Subsection:: *)
(*PubMultiPlot*)


(* Curve segments with their own ranges and styles. *)
Options[PubMultiPlot] = Join[$commonPubOptions,
  {PlotPoints -> 500, PlotRange -> All, PlotRangePadding -> Scaled[0.03]}];

PubMultiPlot[segments_List, opts : OptionsPattern[]] :=
  Module[{n, autoStyles, segStyles, perfGoalOpt, segPlots, combined,
      xR, yR, refLines, epilogItems, gr, xLabel, yLabel, legend,
      getOpt, labelStyleOpt, fs, tfs, lfs, sc, markerLines, markerLabels},
    getOpt[name_] := OptionValue[PubMultiPlot, {opts}, name];

    sc = fontScale[getOpt["ImageWidth"], getOpt["Preset"]];
    fs = resolveFont[getOpt["FontSize"], getOpt["Preset"], "FontSize", sc];
    tfs = resolveFont[getOpt["TickFontSize"], getOpt["Preset"], "TickFontSize", sc];
    lfs = resolveFont[getOpt["LegendFontSize"], getOpt["Preset"], "LegendFontSize", sc];

    n = Length[segments];

    autoStyles = buildPlotStyles[n, getOpt["Colors"], getOpt["ColorScheme"],
      getOpt["Dashing"],
      resolveThickness[getOpt["LineThicknessMode"], getOpt["LineThickness"]]];

    (* optional 3rd element of a segment = its style *)
    segStyles = MapIndexed[
      If[Length[#1] >= 3, #1[[3]], autoStyles[[#2[[1]]]]] &,
      segments
    ];

    perfGoalOpt = If[getOpt["PerformanceGoal"] === Automatic, {},
      {PerformanceGoal -> getOpt["PerformanceGoal"]}];

    (* Plot is HoldAll: see iCurvePlot. *)
    segPlots = MapThread[
      Function[{seg, segStyle},
        Plot @@ Join[
          {seg[[1]], seg[[2]]},
          {PlotStyle -> segStyle,
           PlotPoints -> getOpt[PlotPoints],
           PlotRange -> getOpt[PlotRange]},
          perfGoalOpt
        ]],
      {segments, segStyles}
    ];

    combined = Show[segPlots, PlotRange -> getOpt[PlotRange]];
    {xR, yR} = PlotRange[combined];

    refLines = buildReferenceLines[getOpt["ReferenceLines"], xR, yR,
      getOpt["ReferenceLineStyle"]];
    {markerLines, markerLabels} = buildMarkers[getOpt["Markers"], xR, yR,
      getOpt["MarkerStyle"], getOpt["MarkerLabelPosition"],
      resolveMarkerMag[getOpt["MarkerLabelMagnification"], getOpt["AnnotationMagnification"]],
      getOpt["AnnotationBackground"], Identity];
    epilogItems = Join[buildAnnotations[getOpt["Annotations"],
      getOpt["AnnotationMagnification"], getOpt["AnnotationBackground"]], markerLabels];

    xLabel = makeLabel[getOpt["XLabel"], fs];
    yLabel = makeLabel[getOpt["YLabel"], fs];
    legend = buildLegend[getOpt["Legend"], lfs];

    labelStyleOpt = If[getOpt["LabelStyle"] === None, {},
      {LabelStyle -> getOpt["LabelStyle"]}];

    gr = Show[segPlots, refLines, markerLines,
      Frame -> True,
      Axes -> getOpt["Axes"],
      GridLines -> getOpt["GridLines"],
      GridLinesStyle -> getOpt["GridLinesStyle"],
      FrameLabel -> {xLabel, yLabel},
      FrameStyle -> Directive[Black, Thickness[getOpt["FrameThickness"]]],
      FrameTicksStyle -> Directive[Black,
        FontFamily -> getOpt["FontFamily"], FontSize -> tfs],
      PlotRangePadding -> getOpt[PlotRangePadding],
      PlotRange -> {xR, yR}, (* plot coordinates: logarithms on log axes *)
      AspectRatio -> resolveAspect[getOpt["AspectRatio"], getOpt["Preset"]],
      ImageSize -> resolveWidth[getOpt["ImageWidth"], getOpt["Preset"]],
      Background -> getOpt["Background"],
      Epilog -> epilogItems,
      Sequence @@ ticksOption[getOpt, xR, yR, {False, False}, tfs],
      Sequence @@ labelStyleOpt
    ];

    gr = attachLegend[gr, legend, segStyles, getOpt["LegendPos"],
      resolveMarkerSize[getOpt["LegendMarkerSize"], lfs], getOpt["LegendColumns"]];

    finalizeExport[gr, getOpt["FileBaseName"], getOpt["ExportFormats"],
      getOpt["ExportResolution"], getOpt["Directory"]];

    gr
  ];


(* ::Section:: *)
(*(l,m) mode figures*)


(* ::Subsection:: *)
(*Labels and symbols*)


ModeLabel[l_, m_] := ModeLabel[l, m, ""];
ModeLabel[l_, m_, sym_String] :=
  sym <> "_{" <> If[m < 0,
    ToString[l] <> "," <> ToString[m],
    ToString[l] <> ToString[m]] <> "}";

(* Components of a complex signal and their legend labels. *)
componentFn["Re", h_] := Function[u, Re[h[u]]];
componentFn["Im", h_] := Function[u, Im[h[u]]];
componentFn["Abs", h_] := Function[u, Abs[h[u]]];
componentFn["NegAbs", h_] := Function[u, -Abs[h[u]]];

componentLegend["Re", base_] := "\\mathrm{Re}\\left[" <> base <> "\\right]";
componentLegend["Im", base_] := "\\mathrm{Im}\\left[" <> base <> "\\right]";
componentLegend["Abs", base_] := "\\left|" <> base <> "\\right|";
componentLegend["NegAbs", base_] := "-\\left|" <> base <> "\\right|";

(* Default symbol: "In" -> null infinity, "Up" -> horizon. *)
defaultFieldSymbol["Up"] := "\\Psi^{\\mathcal{H}}";
defaultFieldSymbol[_] := "\\Psi^{\\infty}";

defaultSpectrumSymbol["Up"] := "\\alpha^{\\mathcal{H}}";
defaultSpectrumSymbol[_] := "\\alpha^{\\infty}";

resolveSymbol[Automatic, part_, default_] := default[part];
resolveSymbol[s_, _, _] := s;


(* ::Subsection:: *)
(*PubWaveformPlot*)


(* "Legend" defaults to Automatic here; DeleteCases avoids a duplicate option. *)
Options[PubWaveformPlot] = Join[
  DeleteCases[$commonPubOptions, ("Legend" -> _)],
  {PlotPoints -> 500, PlotRange -> All, PlotRangePadding -> Scaled[0.03],
   "Mode" -> None, "Part" -> "In", "Symbol" -> Automatic,
   "Components" -> {"Re"}, "EccentricityLabel" -> None,
   "Legend" -> Automatic, "ScaleFactor" -> 1, "ScaleLabelPosition" -> "Top"}];

(* LaTeX prefix for a y-axis/legend label rescaled by a power of ten (or any factor): "10^3\," base,
   so the tick numbers stay short (e.g. 3, 2, 1, ...) instead of repeating "0.00" on every tick.
   Used only when "ScaleLabelPosition" -> "YLabel". *)
scaleLabelPrefix[1] := "";
scaleLabelPrefix[s_] := Module[{k = Log10[N[s]]},
  If[Abs[k - Round[k]] < 10^-9, "10^{" <> ToString[Round[k]] <> "}\\,",
    numString[s, 3] <> "\\,"]];

(* Inverse factor "\times 10^{-3}" shown above the y-axis (matplotlib-style offset text), for
   "ScaleLabelPosition" -> "Top": divide a tick number by this to recover the true quantity. *)
scaleOffsetText[1] := "";
scaleOffsetText[s_] := Module[{k = Log10[N[s]]},
  If[Abs[k - Round[k]] < 10^-9, "\\times 10^{" <> ToString[-Round[k]] <> "}",
    "/\\," <> numString[s, 3]]];

PubWaveformPlot[h_, {umin_, umax_}, opts : OptionsPattern[]] :=
  Module[{getOpt, mode, sym, comps, base, labelBase, scale, scalePos, fns, legends, eLab, u,
      xLabel, yLabel, annotations, needsTopFix, passThrough, gr, fs, tfs, lfs, sc},
    getOpt[name_] := OptionValue[PubWaveformPlot, {opts}, name];

    sc = fontScale[getOpt["ImageWidth"], getOpt["Preset"]];
    fs = resolveFont[getOpt["FontSize"], getOpt["Preset"], "FontSize", sc];
    tfs = resolveFont[getOpt["TickFontSize"], getOpt["Preset"], "TickFontSize", sc];
    lfs = resolveFont[getOpt["LegendFontSize"], getOpt["Preset"], "LegendFontSize", sc];

    mode = getOpt["Mode"];
    sym = resolveSymbol[getOpt["Symbol"], getOpt["Part"], defaultFieldSymbol];
    comps = getOpt["Components"];
    base = If[mode === None, sym, ModeLabel[mode[[1]], mode[[2]], sym]];

    scale = getOpt["ScaleFactor"];
    scalePos = getOpt["ScaleLabelPosition"];
    labelBase = If[scalePos === "YLabel", scaleLabelPrefix[scale] <> base, base];
    fns = componentFn[#, If[scale === 1, h, Function[u, scale h[u]]]] & /@ comps;

    (* Automatic: one entry per component (+ eccentricity); None: no legend. *)
    eLab = getOpt["EccentricityLabel"];
    legends = If[getOpt["Legend"] === Automatic,
      With[{auto = componentLegend[#, labelBase] & /@ comps},
        If[eLab === None, auto,
          (# <> ",\\; e_\\star=" <> ToString[N[eLab]]) & /@ auto]],
      getOpt["Legend"]];

    xLabel = If[getOpt["XLabel"] === "x",
   If[getOpt["Part"] === "Up", "(v-v_{LR})/M", "(u-u_{LR})/M"],getOpt["XLabel"]];
    yLabel = If[getOpt["YLabel"] === "y", labelBase, getOpt["YLabel"]];

    (* "ScaleLabelPosition" -> "Top": append the offset text above the y-axis, left-aligned with
       the frame's top-left corner, instead of folding it into the y-axis label. Epilog text placed
       above the frame (Scaled[{0,1}], {Left,Bottom}) needs PlotRangeClipping -> False and extra top
       ImagePadding, or it is silently cropped; iCurvePlot's own Show does not expose either, so
       this case bypasses its internal export and finalizes the export here instead. *)
    annotations = getOpt["Annotations"];
    needsTopFix = (scale =!= 1 && scalePos === "Top");
    If[needsTopFix,
      annotations = Append[annotations,
        {makeLabel[scaleOffsetText[scale], tfs], Offset[{-1.4 tfs, -0.0 tfs}, Scaled[{0, 1}]],
          {Left, Bottom}}]];

    (* Delegate to iCurvePlot with the default labels substituted. *)
    passThrough = Normal@KeyDrop[
      Association[{opts}],
      Join[{"XLabel", "YLabel", "Legend", "Mode", "Part", "Symbol", "Components",
        "EccentricityLabel", "ScaleFactor", "ScaleLabelPosition", "Annotations"},
        If[needsTopFix, {"FileBaseName", "ExportFormats", "ExportResolution", "Directory"}, {}]]];

    gr = iCurvePlot[Plot, Through[fns[u]], {u, umin, umax},
      Join[{"XLabel" -> xLabel, "YLabel" -> yLabel,
        "Legend" -> If[ListQ[legends] && Length[legends] === 1,
          First[legends], legends],
        "Annotations" -> annotations},
        passThrough]];

    If[needsTopFix,
      gr = Show[gr, PlotRangeClipping -> False,
        ImagePadding -> {{Automatic, Automatic}, {Automatic, 2.2 tfs}}];
      finalizeExport[gr, getOpt["FileBaseName"], getOpt["ExportFormats"],
        getOpt["ExportResolution"], getOpt["Directory"]]];

    gr
  ];


(* ::Subsection:: *)
(*PubSpectrumPlot*)


Options[PubSpectrumPlot] = Join[$commonPubOptions,
  {PlotRange -> All, PlotRangePadding -> Scaled[0.03], "Joined" -> True,
   "PlotMarkers" -> None, "Mode" -> None, "Part" -> "In", "Symbol" -> Automatic,
   "ResidueFactor" -> None, "OmegaRange" -> All}];

PubSpectrumPlot[modes_List, opts : OptionsPattern[]] :=
  Module[{getOpt, data, \[Omega]s, vals, sel, \[Omega]range, mode, sym, base,
      xLabel, yLabel, gr, style, legend, labelStyleOpt, fs, tfs, lfs, sc},
    getOpt[name_] := OptionValue[PubSpectrumPlot, {opts}, name];

    sc = fontScale[getOpt["ImageWidth"], getOpt["Preset"]];
    fs = resolveFont[getOpt["FontSize"], getOpt["Preset"], "FontSize", sc];
    tfs = resolveFont[getOpt["TickFontSize"], getOpt["Preset"], "TickFontSize", sc];
    lfs = resolveFont[getOpt["LegendFontSize"], getOpt["Preset"], "LegendFontSize", sc];

    \[Omega]range = getOpt["OmegaRange"];
    data = If[\[Omega]range === All, modes,
      Select[modes, \[Omega]range[[1]] <= #[[1]] <= \[Omega]range[[2]] &]];

    \[Omega]s = data[[All, 1]];
    vals = data[[All, 2]];

    (* Remove the pole at \[Omega] = m \[CapitalOmega]s. *)
    If[getOpt["ResidueFactor"] =!= None,
      vals = (\[Omega]s - getOpt["ResidueFactor"]) vals];

    sel = Select[Transpose[{\[Omega]s, Abs[vals]}], #[[2]] > 0 &];

    mode = getOpt["Mode"];
    sym = resolveSymbol[getOpt["Symbol"], getOpt["Part"], defaultSpectrumSymbol];
    base = If[mode === None, sym, ModeLabel[mode[[1]], mode[[2]], sym]];

    xLabel = makeLabel[
      If[getOpt["XLabel"] === "x", "\\omega", getOpt["XLabel"]],
      fs];
    yLabel = makeLabel[
      If[getOpt["YLabel"] === "y",
        If[getOpt["ResidueFactor"] =!= None,
          "\\left|"<> base <>"\\right|",
          "\\left|" <> base <> "\\right|"],
        getOpt["YLabel"]],
      fs];

    style = getOpt["PlotStyle"];
    If[style === Automatic,
      style = First@buildPlotStyles[1, getOpt["Colors"], getOpt["ColorScheme"],
        getOpt["Dashing"],
        resolveThickness[getOpt["LineThicknessMode"], getOpt["LineThickness"]]]];

    legend = buildLegend[getOpt["Legend"], lfs];

    labelStyleOpt = If[getOpt["LabelStyle"] === None, {},
      {LabelStyle -> getOpt["LabelStyle"]}];

    gr = ListLogPlot[sel,
      Joined -> getOpt["Joined"],
      PlotMarkers -> getOpt["PlotMarkers"],
      PlotStyle -> style,
      Frame -> True,
      Axes -> getOpt["Axes"],
      GridLines -> getOpt["GridLines"],
      GridLinesStyle -> getOpt["GridLinesStyle"],
      FrameLabel -> {xLabel, yLabel},
      FrameStyle -> Directive[Black, Thickness[getOpt["FrameThickness"]]],
      FrameTicksStyle -> Directive[Black,
        FontFamily -> getOpt["FontFamily"], FontSize -> tfs],
      PlotRangePadding -> getOpt[PlotRangePadding],
      PlotRange -> getOpt[PlotRange],
      AspectRatio -> resolveAspect[getOpt["AspectRatio"], getOpt["Preset"]],
      ImageSize -> resolveWidth[getOpt["ImageWidth"], getOpt["Preset"]],
      Background -> getOpt["Background"],
      Sequence @@ labelStyleOpt
    ];

    gr = attachLegend[gr, legend, style, getOpt["LegendPos"],
      resolveMarkerSize[getOpt["LegendMarkerSize"], lfs], getOpt["LegendColumns"]];

    finalizeExport[gr, getOpt["FileBaseName"], getOpt["ExportFormats"],
      getOpt["ExportResolution"], getOpt["Directory"]];

    gr
  ];


(* ::Subsection:: *)
(*PubSpectrumPhasePlot*)


(* Cumulative phase unwrapping: starts exactly at phiRaw[[1]] (the raw value at \[Omega]min), then
   at each step adds the multiple of 2\[Pi] that keeps the increment within (-\[Pi], \[Pi]], giving a smooth,
   continuous curve. Self-contained (no dependence on the built-in Unwrap). *)
unwrapPhase[{}, _] := {};
unwrapPhase[phiRaw_List, False] := phiRaw;
unwrapPhase[phiRaw_List, True] :=
  FoldList[#1 + Mod[#2 - #1 + Pi, 2 Pi] - Pi &, First[phiRaw], Rest[phiRaw]];

Options[PubSpectrumPhasePlot] = Join[$commonPubOptions,
  {PlotRange -> All, PlotRangePadding -> Scaled[0.03], "Joined" -> True,
   "PlotMarkers" -> None, "Mode" -> None, "Part" -> "In", "Symbol" -> Automatic,
   "ResidueFactor" -> None, "OmegaRange" -> All, "Unwrap" -> True}];

PubSpectrumPhasePlot[modes_List, opts : OptionsPattern[]] :=
  Module[{getOpt, data, \[Omega]s, vals, sel, phi, \[Omega]range, mode, sym, base,
      xLabel, yLabel, gr, style, legend, labelStyleOpt, fs, tfs, lfs, sc},
    getOpt[name_] := OptionValue[PubSpectrumPhasePlot, {opts}, name];

    sc = fontScale[getOpt["ImageWidth"], getOpt["Preset"]];
    fs = resolveFont[getOpt["FontSize"], getOpt["Preset"], "FontSize", sc];
    tfs = resolveFont[getOpt["TickFontSize"], getOpt["Preset"], "TickFontSize", sc];
    lfs = resolveFont[getOpt["LegendFontSize"], getOpt["Preset"], "LegendFontSize", sc];

    \[Omega]range = getOpt["OmegaRange"];
    data = If[\[Omega]range === All, modes,
      Select[modes, \[Omega]range[[1]] <= #[[1]] <= \[Omega]range[[2]] &]];

    \[Omega]s = data[[All, 1]];
    vals = data[[All, 2]];

    (* Same regularized quantity as PubSpectrumPlot: (\[Omega] - \[Omega]s) C = i \[Alpha] is smooth across \[Omega]s. *)
    If[getOpt["ResidueFactor"] =!= None,
      vals = (\[Omega]s - getOpt["ResidueFactor"]) vals];

    sel = SortBy[Select[Transpose[{\[Omega]s, vals}], Abs[#[[2]]] > 0 &], First];
    phi = Transpose[{sel[[All, 1]], unwrapPhase[Arg /@ sel[[All, 2]], getOpt["Unwrap"]]}];

    mode = getOpt["Mode"];
    sym = resolveSymbol[getOpt["Symbol"], getOpt["Part"], defaultSpectrumSymbol];
    base = If[mode === None, sym, ModeLabel[mode[[1]], mode[[2]], sym]];

    xLabel = makeLabel[
      If[getOpt["XLabel"] === "x", "\\omega M", getOpt["XLabel"]],
      fs];
    yLabel = makeLabel[
      If[getOpt["YLabel"] === "y", "\\arg\\left(" <> base <> "\\right)", getOpt["YLabel"]],
      fs];

    style = getOpt["PlotStyle"];
    If[style === Automatic,
      style = First@buildPlotStyles[1, getOpt["Colors"], getOpt["ColorScheme"],
        getOpt["Dashing"],
        resolveThickness[getOpt["LineThicknessMode"], getOpt["LineThickness"]]]];

    legend = buildLegend[getOpt["Legend"], lfs];

    labelStyleOpt = If[getOpt["LabelStyle"] === None, {},
      {LabelStyle -> getOpt["LabelStyle"]}];

    gr = ListPlot[phi,
      Joined -> getOpt["Joined"],
      PlotMarkers -> getOpt["PlotMarkers"],
      PlotStyle -> style,
      Frame -> True,
      Axes -> getOpt["Axes"],
      GridLines -> getOpt["GridLines"],
      GridLinesStyle -> getOpt["GridLinesStyle"],
      FrameLabel -> {xLabel, yLabel},
      FrameStyle -> Directive[Black, Thickness[getOpt["FrameThickness"]]],
      FrameTicksStyle -> Directive[Black,
        FontFamily -> getOpt["FontFamily"], FontSize -> tfs],
      PlotRangePadding -> getOpt[PlotRangePadding],
      PlotRange -> getOpt[PlotRange],
      AspectRatio -> resolveAspect[getOpt["AspectRatio"], getOpt["Preset"]],
      ImageSize -> resolveWidth[getOpt["ImageWidth"], getOpt["Preset"]],
      Background -> getOpt["Background"],
      Sequence @@ labelStyleOpt
    ];

    gr = attachLegend[gr, legend, style, getOpt["LegendPos"],
      resolveMarkerSize[getOpt["LegendMarkerSize"], lfs], getOpt["LegendColumns"]];

    finalizeExport[gr, getOpt["FileBaseName"], getOpt["ExportFormats"],
      getOpt["ExportResolution"], getOpt["Directory"]];

    gr
  ];


(* ::Subsection:: *)
(*PubTable*)


Options[PubTable] = {"ColumnLabels" -> None, "RowLabels" -> None, "Corner" -> "",
   "FontSize" -> 14, "Digits" -> 6, "FileBaseName" -> None,
   "ExportFormats" -> {"pdf"}, "ExportResolution" -> 300, "Directory" -> Automatic};

PubTable[data_List, opts : OptionsPattern[]] :=
  Module[{fs = OptionValue["FontSize"], d = OptionValue["Digits"], cell, rows, cols, body, nr, gr},
    cell[x_?NumericQ] := makeLabel[texNumber[x, d], fs];
    cell[s_String] := makeLabel[s, fs];
    cell[_Missing] := makeLabel["\\text{--}", fs];
    cell[other_] := other;
    rows = OptionValue["RowLabels"]; cols = OptionValue["ColumnLabels"];
    body = Map[cell, If[MatrixQ[data, True &], data, List /@ data], {2}];
    If[ListQ[rows], body = MapThread[Prepend, {body, cell /@ rows}]];
    If[ListQ[cols], body = Prepend[body,
       cell /@ If[ListQ[rows], Prepend[cols, OptionValue["Corner"]], cols]]];
    nr = Length[body];
    (* booktabs-like rules: top, below the header, bottom; a rule after the row labels *)
    gr = Grid[body, Alignment -> Center, Spacings -> {2, 1.2},
      Dividers -> {If[ListQ[rows], {2 -> GrayLevel[0.6]}, None],
        {1 -> Black, If[ListQ[cols], 2 -> Black, Nothing], nr + 1 -> Black}}];
    finalizeExport[gr, OptionValue["FileBaseName"], OptionValue["ExportFormats"],
      OptionValue["ExportResolution"], OptionValue["Directory"]];
    gr
  ];


(* ::Subsection:: *)
(*PubModeGrid*)


Options[PubModeGrid] = Join[$commonPubOptions,
  {"Columns" -> 2, "PanelLabels" -> None, "Spacings" -> Scaled[0.02]}];

PubModeGrid[panels_List, opts : OptionsPattern[]] :=
  Module[{getOpt, rows, ncol, labels, labelled, gr},
    getOpt[name_] := OptionValue[PubModeGrid, {opts}, name];

    ncol = getOpt["Columns"];
    (* A flat list is split into rows of "Columns" panels. *)
    rows = If[MatchQ[panels, {_List ..}], panels, Partition[panels, ncol, ncol, 1, {}]];

    labels = getOpt["PanelLabels"];
    If[labels === Automatic,
      labels = Table["(" <> FromCharacterCode[96 + i] <> ")",
        {i, Length[Flatten[rows, 1]]}]];

    labelled = If[labels === None,
      rows,
      Module[{flat, tagged},
        flat = Flatten[rows, 1];
        tagged = MapThread[
          Labeled[#1, annotationLabel[#2, getOpt["AnnotationMagnification"]], Top] &,
          {flat, Take[labels, Length[flat]]}];
        TakeList[tagged, Length /@ rows]
      ]];

    gr = GraphicsGrid[labelled,
      Spacings -> getOpt["Spacings"],
      ImageSize -> resolveWidth[getOpt["ImageWidth"], getOpt["Preset"]],
      Background -> getOpt["Background"]
    ];

    finalizeExport[gr, getOpt["FileBaseName"], getOpt["ExportFormats"],
      getOpt["ExportResolution"], getOpt["Directory"]];

    gr
  ];


(* ::Chapter:: *)
(*End package*)


End[]
EndPackage[]


(* ::Chapter:: *)
(*Usage examples*)


(*
Needs["PubPlots`"]

(* --- A single curve --- *)
PubPlot[Re[psi[u]], {u, -500, 200},
  "XLabel" -> "u/M",
  "YLabel" -> "\\mathrm{Re}\\left[\\Psi^\\infty_{22}\\right]",
  "Legend" -> "e=0.5",
  "FileBaseName" -> "psi_22_criticale05",
  "ExportFormats" -> {"pdf", "eps"}
]

(* --- Several overlaid curves, log-log axes, colour palette --- *)
PubLogLogPlot[{f1[x], f2[x]}, {x, 1, 1000},
  "XLabel" -> "x", "YLabel" -> "f(x)",
  "Legend" -> {"case 1", "case 2"},
  "ColorScheme" -> "Rainbow",
  "Preset" -> "Slide"
]

(* --- Discrete data, explicit colours, log-log axes --- *)
PubListPlot[{data1, data2},
  "XLabel" -> "e", "YLabel" -> "\\mathcal{M}",
  "Joined" -> True,
  "Scale" -> "LogLog",
  "Colors" -> {RGBColor[0.1, 0.2, 0.6], RGBColor[0.85, 0.2, 0.15]},
  "FileBaseName" -> "mismatch_scaling"
]

(* --- Vertical markers with labels (e.g. from EccentricMergerRingdown`MergerMarkers) --- *)
PubPlot[traj["RadiusOfTime"][t], {t, 0, traj["TimeMax"]},
  "XLabel" -> "t/M", "YLabel" -> "r_p/M",
  "Markers" -> {{traj["TimeSharp"], "t_\\#"}, {traj["TimeLightRing"], "t_{\\mathrm{LR}}"}}
]

(* --- Export a graphic built elsewhere --- *)
PubExport[myGraphic, "appendix_figure", "ExportFormats" -> {"pdf", "png"}]

(* --- Composite trajectory in three colours, with reference lines and labels --- *)
{r, lamS, lamLR, lamH} = {traj["RadiusOfLambda"], traj["LambdaSharp"], traj["LambdaLightRing"], traj["LambdaH"]};
PubMultiPlot[
  {
    {r[\[Lambda]], {\[Lambda], 0, lamS}, Directive[DarkBlue, AbsoluteThickness[2]]},
    {r[\[Lambda]], {\[Lambda], lamS, lamLR}, Directive[Orange, AbsoluteThickness[2]]},
    {r[\[Lambda]], {\[Lambda], lamLR, lamH}, Directive[DarkGreen, AbsoluteThickness[2]]}
  },
  "XLabel" -> "\\lambda",
  "YLabel" -> "r_p(\\lambda)/M",
  "Legend" -> {"\\lambda<\\lambda_\\#", "\\lambda_\\#<\\lambda<\\lambda_{\\mathrm{LR}}", "\\lambda>\\lambda_{\\mathrm{LR}}"},
  "LegendPos" -> {0.75, 0.8},
  "ReferenceLines" -> {lamS, lamLR},
  "ReferenceLineStyle" -> Directive[Black, Dashed, AbsoluteThickness[1]],
  "Annotations" -> {
    {"\\lambda_\\#", {lamS, 9.5}},
    {"\\lambda_{\\mathrm{LR}}", {lamLR, 9.5}}
  },
  "AnnotationMagnification" -> 1.2,
  "ImageWidth" -> 700,
  "FileBaseName" -> "trajectory_epochs"
]
*)
