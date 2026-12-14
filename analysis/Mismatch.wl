(* ::Package:: *)

BeginPackage["Mismatch`"]


(* ::Title:: *)
(*Functions to compute mismatches between time domain signals.*)


(* ::Chapter:: *)
(*Begin package*)


(* Overlap and mismatch of time-domain waveforms for white noise.*)


(* ===== WINDOWING ===== *)

PlanckTaperWindow::usage = "PlanckTaperWindow[t, {t1,t2,t3,t4}] gives the Planck-taper window at t: 0 outside
(t1,t4), 1 on [t2,t3], and a smooth (C\[Infinity]) rise/fall on (t1,t2)/(t3,t4). Requires t1<t2<=t3<t4.";

PlanckTaper::usage = "PlanckTaper[data, {tmin,tmax}, taperFraction] applies PlanckTaperWindow to {t,value}
pairs, tapering over taperFraction*(tmax-tmin) at each end (taperFraction < 1/2, default 1/10). Returns
{t, windowed value} pairs; use [[All,2]] for Mismatch / OptimalOverlap.
Optional: for signals that do not vanish at the window edges
(e.g. the homoclinic waveform), it lowers the weight of the edges, where a time shift moves signal in or out
of the window. Too large a taperFraction discards signal and can bias the mismatch.";

PlanckTaperValues::usage = "PlanckTaperValues[values, taperFraction] (default 1/10) applies the Planck taper directly to a
plain list of samples assumed uniformly spaced, and returns a plain list of the same length. Same windowing as
PlanckTaper but without carrying the time column around.";


(* ===== SAMPLING ===== *)

TimeGrid::usage = "TimeGrid[{tmin,tmax}, \[Delta]t] returns the uniform time grid Range[tmin,tmax,\[Delta]t].";

SampleWaveform::usage = "SampleWaveform[h, {tmin,tmax}, \[Delta]t] evaluates the waveform function h on the uniform
grid TimeGrid[{tmin,tmax},\[Delta]t] and returns the plain list of samples. 
SampleWaveform[h, tgrid] samples on a grid that has already been built.
Outside DataReader`TimeWindow[...] the waveforms of DataReader keep only the analytic terms of Paper II; such samples are numeric and are not flagged.";


(* ===== INNER PRODUCT, NORM, OVERLAP, MISMATCH ===== *)

InnerProduct::usage = "InnerProduct[h1, h2, \[Delta]t] computes the scalar product
(h1|h2) = 2 Re Integral dt Conjugate[h1(t)] h2(t) for white noise (Paper II, Sec. V; the window \[Chi] is applied beforehand).
h1 and h2 are lists of samples (real or complex) taken with a uniform time step \[Delta]t.";

SignalNorm::usage = "SignalNorm[h, \[Delta]t] returns Sqrt[InnerProduct[h,h,\[Delta]t]], the norm of a sampled signal.";


OptimalOverlap::usage = "OptimalOverlap[h1, h2, \[Delta]t] or OptimalOverlap[h1, h2, \[Delta]t, maxLag] gives the
maximum of (h1|h2) over the time shift \[CapitalDelta]t and the phase shift \[CapitalDelta]\[Phi]: the modulus of the
complex overlap, maximised over \[CapitalDelta]t with a zero-padded FFT cross-correlation (linear, no wrap-around).
maxLag limits the search to |\[CapitalDelta]t| <= maxLag (default Automatic, no limit).";

Mismatch::usage = "Mismatch[h1, h2, \[Delta]t] (or Mismatch[h1,h2,\[Delta]t,maxLag]) computes the mismatch,
\[ScriptCapitalM] = 1 - OptimalOverlap[h1,h2,\[Delta]t]/(SignalNorm[h1,\[Delta]t] SignalNorm[h2,\[Delta]t]).
h1 and h2 are sampled signals (real or complex), already regularized/windowed and evaluated on the same
uniform time grid.";

MismatchOfWaveforms::usage = "MismatchOfWaveforms[h1, h2, {tmin,tmax}, \[Delta]t] samples the two waveform FUNCTIONS
h1 and h2 on the same uniform grid, optionally tapers them, and returns their mismatch. 
Options:
  \"TaperFraction\" -> 0 (default: no taper) or a value < 1/2, applied with PlanckTaperValues. A non-zero value
    lowers the weight of the window edges for signals that do not decay there (homoclinic orbit).
  \"MaxLag\" -> Automatic, forwarded to OptimalOverlap.
  \"Polarizations\" -> False. When True, returns {\[ScriptCapitalM]plus, \[ScriptCapitalM]cross} by applying the mismatch separately to Re[h]
    and -Im[h] (with the convention h = h+ - I hx) instead of the single complex-signal mismatch.";

MismatchPolarizations::usage = "MismatchPolarizations[h1, h2, \[Delta]t] returns {\[ScriptCapitalM]plus, \[ScriptCapitalM]cross}, the mismatches of the
two polarizations taken separately, for sampled complex signals with the convention h = h+ - I hx.
MismatchPolarizations[h1,h2,\[Delta]t,maxLag] restricts the time-shift search.";


PlanckTaper::badfrac = "taperFraction must be < 1/2 (it is spent at EACH end); got `1`.";

Mismatch::badlen = "The two sampled signals must have the same length; got `1` and `2`.";

SampleWaveform::nonnum = "The waveform returned a non-numeric value at `1` sample point(s) (first at t = `2`).";


(* ::Chapter:: *)
(*Begin private*)


Begin["`Private`"]


(* ::Section:: *)
(*Windowing*)


(* ::Text:: *)
(*Planck-taper window: C\[Infinity] smooth, exactly 0 outside [t1,t4]*)
(*and exactly 1 inside [t2,t3]; it rises from 0 to 1 on (t1,t2) and falls from 1 to 0 on (t3,t4).*)
(*It smooths the edges of the window \[Chi](t), which is 1 inside the time window and 0 outside.*)


(*sigmoid[z] = 1/(Exp[z]+1), saturated at |z| = 300 so that the squared window never underflows.*)
sigmoid[z_?NumericQ]:=Which[z>300,0,z<-300,1,True,1/(Exp[z]+1)]

PlanckTaperWindow[t_,{t1_,t2_,t3_,t4_}]:=Which[
t<=t1,0,
t1<t<t2,sigmoid[(t2-t1)/(t-t1)+(t2-t1)/(t-t2)],
t2<=t<=t3,1,
t3<t<t4,sigmoid[-(t4-t3)/(t-t3)-(t4-t3)/(t-t4)],
t>=t4,0
]


PlanckTaper[data_,TimeRange_,taperFraction_:1/10]:=Module[{tmin,tmax,T,w,t1,t2,t3,t4,ts,vals,window},
If[taperFraction>=1/2,
	Message[PlanckTaper::badfrac,taperFraction];Return[$Failed]
];
{tmin,tmax}=TimeRange;
T=tmax-tmin;
w=taperFraction T;
t1=tmin;t2=tmin+w;t3=tmax-w;t4=tmax;
ts=data[[All,1]];
vals=data[[All,2]];
window=PlanckTaperWindow[#,{t1,t2,t3,t4}]&/@ts;
Transpose[{ts,window vals}]
]


(*Same window applied to a list of samples only (no time column).*)
PlanckTaperValues[vals_List,taperFraction_:1/10]:=Module[{n,w,idx},
If[taperFraction>=1/2,
	Message[PlanckTaper::badfrac,taperFraction];Return[$Failed]
];
n=Length[vals];
If[taperFraction<=0,Return[vals]];
w=taperFraction (n-1);
idx=Range[0,n-1];
(PlanckTaperWindow[#,{0,w,(n-1)-w,n-1}]&/@idx) vals
]


(* ::Section:: *)
(*Sampling*)


TimeGrid[{tmin_,tmax_},\[Delta]t_]:=Range[tmin,tmax,\[Delta]t]


SampleWaveform[h_,tgrid_List]:=Module[{vals,bad},
vals=h/@tgrid;
bad=Position[vals,x_/;!NumericQ[x],{1},Heads->False];
If[bad=!={},
	Message[SampleWaveform::nonnum,Length[bad],tgrid[[bad[[1,1]]]]]
];
vals
]

SampleWaveform[h_,{tmin_,tmax_},\[Delta]t_]:=SampleWaveform[h,TimeGrid[{tmin,tmax},\[Delta]t]]


(* ::Section:: *)
(*Scalar product, norm, optimal overlap and mismatch*)


(* ::Text:: *)
(*For white noise the inner product reduces to*)
(**)
(*(h1|h2) = 2 Re Integral dt \[Chi](t)^2 Conjugate[h1(t)] h2(t),*)
(**)
(*and the mismatch is M = 1 - Max_{t_c, \[Phi]_c} (h1|h2)/Sqrt[(h1|h1)(h2|h2)].*)


(*The inner product is a dot product of the samples. The maximisation over time shift and phase uses an*)
(*FFT cross-correlation: Abs[] of the complex overlap maximises over the phase, and its largest value over*)
(*the lags maximises over t_c. Real or complex signals are accepted.*)


InnerProduct[h1_,h2_,\[Delta]t_]:=2 Re[\[Delta]t (Conjugate[h1] . h2)]


SignalNorm[h_,\[Delta]t_]:=Sqrt[InnerProduct[h,h,\[Delta]t]]


(* The FFT correlation is circular: both signals are zero-padded to MM >= 2 NN (a power of two) so that it
   equals the linear correlation for every lag. With the symmetric Fourier normalisation,
   corr_k = Sqrt[MM] InverseFourier[Conjugate[Fourier[h1p]] Fourier[h2p]]_k. *)
OptimalOverlap[h1_,h2_,\[Delta]t_,maxLag_:Automatic]:=Module[
{NN=Length[h1],MM,h1p,h2p,corr,candidates,lagIndex,lags},
If[Length[h2]=!=NN,
	Message[Mismatch::badlen,NN,Length[h2]];Return[$Failed]
];
MM=2^Ceiling[Log2[2 NN]]; (* >= 2 NN: eliminates circular wrap-around; power of two: fast FFT *)
h1p=PadRight[h1,MM];
h2p=PadRight[h2,MM];
corr=InverseFourier[Conjugate[Fourier[h1p]] Fourier[h2p]];
candidates=Abs[corr];
lagIndex=Range[0,MM-1];
lagIndex=If[#>MM/2,#-MM,#]&/@lagIndex; (* map FFT index 0..MM-1 to signed lag index *)
lags=\[Delta]t lagIndex;
If[maxLag=!=Automatic,
	candidates=Pick[candidates,Thread[Abs[lags]<=maxLag]];
];
2 \[Delta]t Sqrt[MM] Max[candidates]
]


Mismatch[h1_,h2_,\[Delta]t_,maxLag_:Automatic]:=Module[{overlap},
overlap=OptimalOverlap[h1,h2,\[Delta]t,maxLag];
If[overlap===$Failed,Return[$Failed]];
1-overlap/(SignalNorm[h1,\[Delta]t] SignalNorm[h2,\[Delta]t])
]


(*Convention h = h+ - i hx: each polarisation is compared separately, with its own*)
(*maximisation over the time shift and the sign (the polarisations are real).*)
MismatchPolarizations[h1_,h2_,\[Delta]t_,maxLag_:Automatic]:={
	Mismatch[Re[h1],Re[h2],\[Delta]t,maxLag],
	Mismatch[-Im[h1],-Im[h2],\[Delta]t,maxLag]
}


(* ::Section:: *)
(*Front-end: sample, taper and compare in one call*)


Options[MismatchOfWaveforms]={
	"TaperFraction"->0,
	"MaxLag"->Automatic,
	"Polarizations"->False
};

MismatchOfWaveforms[h1_,h2_,{tmin_,tmax_},\[Delta]t_,opts:OptionsPattern[]]:=Module[
{tgrid,v1,v2,frac,maxLag},
frac=OptionValue["TaperFraction"];
maxLag=OptionValue["MaxLag"];

tgrid=TimeGrid[{tmin,tmax},\[Delta]t];
v1=SampleWaveform[h1,tgrid];
v2=SampleWaveform[h2,tgrid];

If[frac>0,
	v1=PlanckTaperValues[v1,frac];
	v2=PlanckTaperValues[v2,frac];
];
If[v1===$Failed||v2===$Failed,Return[$Failed]];

If[TrueQ[OptionValue["Polarizations"]],
	MismatchPolarizations[v1,v2,\[Delta]t,maxLag],
	Mismatch[v1,v2,\[Delta]t,maxLag]
]
]


(* ::Chapter:: *)
(*End package*)


End[]
EndPackage[]
