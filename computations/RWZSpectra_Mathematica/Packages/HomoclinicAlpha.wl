(* ::Package:: *)

(* :Title: HomoclinicAlpha *)
(* :Context: HomoclinicAlpha` *)
(* :Summary:
     Fourier amplitudes alpha^In(omega) and alpha^Up(omega) of the Regge-Wheeler-Zerilli master
     function sourced by a particle on the homoclinic orbit of eccentricity e (Paper II).
     rs = (6+2e)/(1+e) is the radius of the unstable circular orbit (periastron) and
     ra = 2 rs/(rs-4) the apastron. The orbit has an outgoing branch (sr = +1, rp from rs to ra)
     and an ingoing branch (sr = -1); t_p = phi_p = 0 at apastron. Units G = c = M = 1.
     The homogeneous solutions are not rescaled: the orbit stays away from the horizon.
     The definitions are those of the production scripts ComputeChomoclinicIn.wls (alpha^In)
     and ComputeChomoclinicUp.wls (alpha^Up), with the radial integral split at
     rmid = Min[rs+1/10, ra] as in Paper II (rmid = rs+1/10 for every e > 0.0083).
     The public functions are defined at the end.
*)

BeginPackage["HomoclinicAlpha`", {"HSCSolverHomogeneousRWZ`", "InverseWronskian`"}];

HomoclinicAlphaIn::usage =
  "HomoclinicAlphaIn[l, m, rs, omega, precision, invW, orderOfMagnitude, omegaThreshold] gives alpha^In(omega) \
for the homoclinic orbit with periastron rs. invW is the inverse Wronskian, a function of omega \
(see OneOver2iwAinDataFunction). Both branches are integrated from rs to ra (Levin rule on [rs, rmid], \
double-exponential rule on [rmid, ra], rmid = Min[rs+1/10, ra]). If an integration fails or loses precision it is repeated with \
10 more digits, up to 60. The result is 0 for omega = 0, for |omega| > omegaThreshold (default Infinity) \
and when |alpha| <= orderOfMagnitude.";

HomoclinicAlphaUp::usage =
  "HomoclinicAlphaUp[l, m, rs, omega, precision, invW, orderOfMagnitude, omegaThreshold] gives alpha^Up(omega), \
computed as HomoclinicAlphaIn with the Up solution (precision raised up to 80).";

HomoclinicAlphaResonant::usage =
  "HomoclinicAlphaResonant[l, m, rs, radiation] gives the closed-form amplitude at the resonant frequency \
|m| Omega_star, for radiation = \"In\" or \"Up\". It sets the negligibility threshold of the spectrum.";

HomoclinicOmegaStar::usage =
  "HomoclinicOmegaStar[rs] gives Omega_star = rs^(-3/2), the frequency of the unstable circular orbit.";

HomoclinicThreshold::usage =
  "HomoclinicThreshold[l, m, rs, sign, radiation, orderOfMagnitude, omegaCut, precision, invW] scans about 40 \
equally spaced frequencies from m Omega_star towards sign*omegaCut and returns the grid point that follows the \
first frequency at which alpha falls below orderOfMagnitude, or sign*Infinity if there is none.";

$HomoclinicTimeout::usage =
  "$HomoclinicTimeout is the time limit in seconds of each numerical integration (default 300). An integration \
that exceeds it gives Indeterminate and is repeated at higher precision.";

Begin["`Private`"];

$HomoclinicTimeout = 300;


(* ::Section:: *)
(*Constants and angular functions*)


(* Units: G = c = M = 1. *)
M=1;

g[rp_,rs_]:=Sqrt[4-rs(1-2/rp)]
\[CapitalGamma]s[rs_]:=Sqrt[(rs-3)/(rs(6-rs))];

Ylm=Function[{l,m}, SphericalHarmonicY[l,m,\[Pi]/2,0]];
D\[Theta]Ylm=Function[{l,m}, D[SphericalHarmonicY[l,m,\[Theta],0],\[Theta]]/.{\[Theta]-> \[Pi]/2}];

\[Gamma][l_]:=((l+2)(l-1))/2
\[CapitalLambda][l_,rG_]:=\[Gamma][l]+(3M)/rG


(* ::Section:: *)
(*Geodesic*)


(* rpdot(rp, rs, sr): dr/dt on the outgoing (sr = +1) or ingoing (sr = -1) branch. *)
rpdot[rp_,rs_,sr_]:=(sr (rp-rs) (rp-2) g[rp,rs])/((rs-2) rp^2);

(* t_p(rp, rs, sr) and phi_p(rp, rs, sr): coordinate time and azimuthal angle on branch sr, both zero at apastron. *)
tp[rp_,rs_,sr_]:=sr(
  sr \[Phi]p[rp,rs,sr]/\[CapitalOmega]p[rs,rs]
  +4 ArcCoth[2/g[rp,rs]]
  +(2 (rs-2) (8+rs-rs^2))/(rs-4)^(3/2)*ArcTan[g[rp,rs]/Sqrt[rs-4]]
  -rp (rs-2)/(rs-4) g[rp,rs]
)

\[Phi]p[rp_,rs_,sr_]:=(-sr) (2 rs ArcTanh[Sqrt[(4 rp-(-2+rp) rs)/(rp (6-rs))]])/Sqrt[(6-rs) rs];(*-sr Sqrt[rs/(6-rs)] Log[Abs[(Sqrt[6-rs]+g[rp,rs])/(Sqrt[6-rs]-g[rp,rs])]]*)

(* Omega_p = d(phi)/dt, always positive; Omega_p(rs, rs) = rs^(-3/2). *)
\[CapitalOmega]p[rp_,rs_]:=Module[{},
  Return[(rs^(3/2) (-2+rp))/((-2+rs) rp^3) ](*always positive*)
];

(* phi0(rs, sr, orbit): phase constants used in \[Alpha]s *)
\[Phi]0[rs_,sr_,orbit_]:=Module[{},
  If[orbit=="plunge",
    If[rs==6,Return[-((6+11 \[Pi]-2 Sqrt[2] ArcCoth[Sqrt[2]])/(6 Sqrt[3]))],
      Return[1/rs^(3/2) (-4 ArcCoth[2/Sqrt[6-rs]]+4 ArcCoth[2/Sqrt[4-rs/3]]+1/(-4+rs)^(3/2) (-2+rs) (rs Sqrt[-24+10 rs-rs^2]-
        Sqrt[3] Sqrt[-48+16 rs-rs^2]+2 (-8-rs+rs^2) ArcTan[Sqrt[(6-rs)/(-4+rs)]]-
        2 (-8-rs+rs^2) ArcTan[Sqrt[(4-rs/3)/(-4+rs)]]))]]
  ];

  If[orbit=="homoclinic",
    Return[1/rs^(3/2) sr (-4 ArcCoth[2/Sqrt[6-rs]]+((-2+rs) (\[Sqrt](-((-6+rs) (-4+rs))) rs+2 (-8+(-1+rs) rs) ArcSin[Sqrt[6-rs]/Sqrt[2]]))/(-4+rs)^(3/2))]
  ]

]


(* ::Section:: *)
(*Sources*)


(* Non-rescaled source coefficients and their radial derivatives (used in Hp) *)
Bodd[l_,m_,rs_,rp_]:=(16 \[Pi] (-2+rp)^3 rs^2 (rp^2 (-3+rs)+rs^2) D\[Theta]Ylm[l,m])/(l (1+l) rp^6 Sqrt[-3+rs] (-2+rs)^2 \[Gamma][l]);
Beven[l_,m_,rs_,rp_]:=(8 \[Pi] (-2+rp)^3 rs (rp^2 (-3+rs)+rs^2) Ylm[l,m])/(rp^4 (-2+rs) Sqrt[(-3+rs) rs] (1+\[Gamma][l]) (3+rp \[Gamma][l]));
Aodd[l_,m_,rs_,rp_,sr_]:=(16 \[Pi] (-2+rp)^2 rs ((-8 rp^3+5 rp^2 (3+rp) rs-rp^2 (5+rp) rs^2+(-7+2 rp) rs^3)/Sqrt[-3+rs]+
  I m Sqrt[-((rp (rp (-4+rs)-2 rs))/(-3+rs))] rs^(3/2) (-rp+rs) sr) D\[Theta]Ylm[l,m])/(l (1+l) rp^7 (-2+rs)^2 \[Gamma][l]);

Aeven[l_,m_,rs_,rp_,sr_]:=1/(rp^5 (-2+rs)) 8 \[Pi] (-2+rp)^2 Ylm[l,m] ((4 I m Sqrt[rp] rs (-rp+rs) Sqrt[(-rp (-4+rs)+2 rs)/(-3+rs)] sr)/(l (1+l) (3+rp \[Gamma][l]))+
  Sqrt[(-3+rs) rs] (-((2 (l+l^2-2 m^2) rs^2 Gamma[-1+l])/((-3+rs) Gamma[3+l]))-
    ((3 (2 rp^3 (-4+rs)+rp^2 (-3+rs) rs+3 rs^3+rp rs^3))/((-3+rs) rs)+rp \[Gamma][l] (rp^2 (6+rp)+
      (8 rs^2)/(-3+rs)+(rp^3+(rp rs^2)/(-3+rs)) \[Gamma][l]))/((1+\[Gamma][l]) (3+rp \[Gamma][l])^2)));


(*Derivatives of the sources; non-rescaled*)
DBodd[l_,m_,rs_,rp_]:=-((16 \[Pi] (-2+rp)^2 rs^2 (-8 rp^2 (-3+rs)+rp^3 (-3+rs)-12 rs^2+
  3 rp rs^2) D\[Theta]Ylm[l,m])/(l (1+l) rp^7 Sqrt[-3+rs] (-2+rs)^2 \[Gamma][l]));

DBeven[l_,m_,rs_,rp_]:=(8 \[Pi] (-2+rp)^2 rs Ylm[l,m] (3 (4 rp^2 (-3+rs)+rp^3 (-3+rs)+8 rs^2-rp rs^2)+
  2 rp (3 rp^2 (-3+rs)+5 rs^2-rp rs^2) \[Gamma][l]))/(rp^5 (-2+rs) Sqrt[(-3+rs) rs] (1+\[Gamma][l]) (3+rp \[Gamma][l])^2);

DAodd[l_,m_,rs_,rp_,sr_]:=1/(l (1+l) rp^8 (-2+rs)^2 \[Gamma][l]) 16 \[Pi] (-2+rp) rs ((-2+rp) rp ((-10 rp (-3+rs) rs+
  2 rs^3-3 rp^2 (8-5 rs+rs^2))/Sqrt[-3+rs]-
  I m Sqrt[-((rp (rp (-4+rs)-2 rs))/(-3+rs))] rs^(3/2) sr+
  (I m (rp-rs) (rp (-4+rs)-rs) rs^(3/2) sr)/(Sqrt[-((rp (rp (-4+rs)-2 rs))/(-3+rs))] (-3+rs)))-
  7 (-2+rp) ((-8 rp^3+5 rp^2 (3+rp) rs-rp^2 (5+rp) rs^2+(-7+2 rp) rs^3)/Sqrt[-3+rs]+I m Sqrt[-((rp (rp (-4+rs)-2 rs))/(-3+rs))] rs^(3/2) (-rp+rs) sr)+
  2 rp ((-8 rp^3+5 rp^2 (3+rp) rs-rp^2 (5+rp) rs^2+(-7+2 rp) rs^3)/Sqrt[-3+rs]+
    I m Sqrt[-((rp (rp (-4+rs)-2 rs))/(-3+rs))] rs^(3/2) (-rp+rs) sr)) D\[Theta]Ylm[l,m];

DAeven[l_,m_,rs_,rp_,sr_]:=1/(rp^6 (-2+rs)) 8 \[Pi] (-2+rp) Ylm[l,m] ((8 I m rp^(3/2) rs (-rp+rs) Sqrt[(-rp (-4+rs)+2 rs)/(-3+rs)] sr)/(l (1+l) (3+rp \[Gamma][l]))-
  ((-2+rp) rp (4 I m rp (rp (-4+rs)-2 rs) (rp-rs) rs^2 sr \[Gamma][l] (1+\[Gamma][l]) (3+rp \[Gamma][l])-
    2 I m rp (rp-rs) (-4+rs) rs^2 sr (1+\[Gamma][l]) (3+rp \[Gamma][l])^2+
    4 I m rp rs^2 (-rp (-4+rs)+2 rs) sr (1+\[Gamma][l]) (3+rp \[Gamma][l])^2+
    2 I m (rp-rs) rs^2 (-rp (-4+rs)+2 rs) sr (1+\[Gamma][l]) (3+rp \[Gamma][l])^2-
    l (1+l) Sqrt[rp rs] Sqrt[-rp (-4+rs)+2 rs] (-9 (6 rp^2 (-4+rs)+2 rp (-3+rs) rs+rs^3)-
      3 (18 rp^2 (-3+rs) rs+2 rs^3-rp rs^3+2 rp^3 (-4-5 rs+2 rs^2)) \[Gamma][l]+
      2 rp rs (-9 rp^2 (-3+rs)-rp^3 (-3+rs)+rs^2) \[Gamma][l]^2-
      2 rp^4 (-3+rs) rs \[Gamma][l]^3)))/(l (1+l) Sqrt[rp (-3+rs)] rs Sqrt[-rp (-4+rs)+2 rs] (1+\[Gamma][l]) (3+rp \[Gamma][l])^3)+
  2 rp Sqrt[(-3+rs) rs] (-((2 (l+l^2-2 m^2) rs^2 Gamma[-1+l])/((-3+rs) Gamma[3+l]))-((3 (2 rp^3 (-4+rs)+
    rp^2 (-3+rs) rs+3 rs^3+
    rp rs^3))/((-3+rs) rs)+rp \[Gamma][l] (rp^2 (6+rp)+(8 rs^2)/(-3+rs)+(rp^3+(rp rs^2)/(-3+rs)) \[Gamma][l]))/((1+\[Gamma][l]) (3+rp \[Gamma][l])^2))-
  5 (-2+rp) ((4 I m Sqrt[rp] rs (-rp+rs) Sqrt[(-rp (-4+rs)+2 rs)/(-3+rs)] sr)/(l (1+l) (3+rp \[Gamma][l]))+
    Sqrt[(-3+rs) rs] (-((2 (l+l^2-2 m^2) rs^2 Gamma[-1+l])/((-3+rs) Gamma[3+l]))-
      ((3 (2 rp^3 (-4+rs)+rp^2 (-3+rs) rs+3 rs^3+rp rs^3))/((-3+rs) rs)+rp \[Gamma][l] (rp^2 (6+rp)+
        (8 rs^2)/(-3+rs)+(rp^3+(rp rs^2)/(-3+rs)) \[Gamma][l]))/((1+\[Gamma][l]) (3+rp \[Gamma][l])^2))));


(* ::Section:: *)
(*Kernels K and resonant amplitude*)


(* K functions (not rescaled), used in \[Alpha]s *)
KOddIn[l_,m_,rs_,w_,rp_,sr_,homo\[Psi]in_,d\[Psi]homoin_]:=Module[{\[Psi]in,d\[Psi]in},
  {\[Psi]in,d\[Psi]in}={homo\[Psi]in[rp],d\[Psi]homoin[rp]};

  (rp/(rp-2)*\[Psi]in*Aodd[l,m,rs,rp,sr]+(-(d\[Psi]in /(rp-2))rp+ (2 \[Psi]in)/(rp-2)^2)Bodd[l,m,rs,rp])
];

KEvenIn[l_,m_,rs_,w_,rp_,sr_,homo\[Psi]in_,d\[Psi]homoin_]:=Module[{\[Psi]in,d\[Psi]in},
  {\[Psi]in,d\[Psi]in}={homo\[Psi]in[rp],d\[Psi]homoin[rp]};

  (rp/(rp-2)*\[Psi]in*Aeven[l,m,rs,rp,sr]+(-(d\[Psi]in /(rp-2))rp+ (2 \[Psi]in)/(rp-2)^2)Beven[l,m,rs,rp])
];

KOddUp[l_,m_,rs_,w_,rp_,sr_,homo\[Psi]up_,d\[Psi]homoup_]:=Module[{\[Psi]up,d\[Psi]up},
  {\[Psi]up,d\[Psi]up}={homo\[Psi]up[rp],d\[Psi]homoup[rp]};

  (rp/(rp-2)*\[Psi]up*Aodd[l,m,rs,rp,sr]+(-(d\[Psi]up /(rp-2))rp+ (2 \[Psi]up)/(rp-2)^2)Bodd[l,m,rs,rp])
];

KEvenUp[l_,m_,rs_,w_,rp_,sr_,homo\[Psi]up_,d\[Psi]homoup_]:=Module[{\[Psi]up,d\[Psi]up},
  {\[Psi]up,d\[Psi]up}={homo\[Psi]up[rp],d\[Psi]homoup[rp]};

  (rp/(rp-2)*\[Psi]up*Aeven[l,m,rs,rp,sr]+(-(d\[Psi]up /(rp-2))rp+ (2 \[Psi]up)/(rp-2)^2)Beven[l,m,rs,rp])
]

(* \[Alpha]s: closed-form amplitude at the resonant frequency omega_s = |m| \[CapitalOmega]p(rs,rs),
   combining the outgoing and ingoing branches; used to set the negligibility threshold. *)
\[Alpha]s[l_,m_,rs_,PART_,orbit_]:=Module[{\[CapitalOmega]s,\[Omega]s,homo\[Psi]ineven,d\[Psi]homoineven,homo\[Psi]inodd
  ,d\[Psi]homoinodd,homo\[Psi]upeven,d\[Psi]homoupeven,homo\[Psi]upodd,d\[Psi]homoupodd
  ,Ks1,Ks2,r0In,r0Up,PHI01,PHI02,PHI0,\[Alpha]s,invWs,inverseWronskian},

  r0In=6;
  r0Up=4;
  \[CapitalOmega]s=\[CapitalOmega]p[rs,rs];
  \[Omega]s=Abs[m] \[CapitalOmega]s;

  inverseWronskian=OneOver2iwAinDataFunction[l];

  invWs=inverseWronskian[\[Omega]s];

  If[PART=="In"&&orbit=="homoclinic",
    If[EvenQ[l+Abs[m]],
      {homo\[Psi]ineven, d\[Psi]homoineven} = ZsolverIn[l, N[\[Omega]s,30], r0In][[1;;2]];
      Ks1=KEvenIn[l,Abs[m],rs,\[Omega]s,rs,1,homo\[Psi]ineven,d\[Psi]homoineven];(*outgoing part of the traj*)
      Ks2=KEvenIn[l,Abs[m],rs,\[Omega]s,rs,-1,homo\[Psi]ineven,d\[Psi]homoineven],(*ingoing part of the traj*)
      {homo\[Psi]inodd, d\[Psi]homoinodd} = RWsolverIn[l, N[\[Omega]s,30], r0In][[1;;2]];
      Ks1=KOddIn[l,Abs[m],rs,\[Omega]s,rs,1,homo\[Psi]inodd,d\[Psi]homoinodd];
      Ks2=KOddIn[l,Abs[m],rs,\[Omega]s,rs,-1,homo\[Psi]inodd,d\[Psi]homoinodd]]
  ];

  If[PART=="Up"&&orbit=="homoclinic",
    If[EvenQ[l+Abs[m]],
      {homo\[Psi]upeven, d\[Psi]homoupeven} = ZsolverUp[l, N[\[Omega]s,30], r0Up][[1;;2]];
      Ks1=KEvenUp[l,Abs[m],rs,\[Omega]s,rs,1,homo\[Psi]upeven,d\[Psi]homoupeven];(*outgoing part of the traj*)
      Ks2=KEvenUp[l,Abs[m],rs,\[Omega]s,rs,-1,homo\[Psi]upeven,d\[Psi]homoupeven],(*ingoing part of the traj*)
      {homo\[Psi]upodd, d\[Psi]homoupodd} = RWsolverUp[l, N[\[Omega]s,30], r0Up][[1;;2]];
      Ks1=KOddUp[l,Abs[m],rs,\[Omega]s,rs,1,homo\[Psi]upodd,d\[Psi]homoupodd];
      Ks2=KOddUp[l,Abs[m],rs,\[Omega]s,rs,-1,homo\[Psi]upodd,d\[Psi]homoupodd]]
  ];

  If[orbit=="homoclinic",
    PHI01=\[Phi]0[rs,1,orbit];
    PHI02=\[Phi]0[rs,-1,orbit];

    \[Alpha]s=invWs (-Ks1 Exp[-I Abs[m] PHI01] + Ks2 Exp[-I Abs[m] PHI02])
  ];

  Return[\[Alpha]s]
]


(* ::Section:: *)
(*Integrand*)


(* Hp: integrand H'(r) at radius rp on branch sr, for the non-rescaled homogeneous solution
   homo\[Psi] and its derivative d\[Psi]homo. *)
Hp[l_, m_, rs_, \[Omega]_, rp_, sr_,homo\[Psi]_, d\[Psi]homo_]:=Module[
  {parity,\[Psi],d\[Psi],V,A,B,DA,DB,Coeff\[Psi],Coeff\[Psi]p,Coeff\[Psi]2,Coeff\[Psi]p2,KK,dKdr},
  (*Hp stands for "Hprime"*)

  If[EvenQ[l + m],
    parity="even",
    parity="odd"];

  {\[Psi], d\[Psi]} = {homo\[Psi][rp], d\[Psi]homo[rp]};

  Switch[parity,
    "odd",(
      A = Aodd[l, m, rs, rp, sr];
      B = Bodd[l, m, rs, rp];
      DA = DAodd[l, m, rs, rp, sr];
      DB = DBodd[l, m, rs, rp];
      V = ((-2+rp) (-6+l rp+l^2 rp))/rp^4;(*odd potential*)
    ),
    "even",
    (
      A = Aeven[l, m, rs, rp, sr];
      B = Beven[l, m, rs, rp];
      DA = DAeven[l, m, rs, rp, sr];
      DB = DBeven[l, m, rs, rp];
      V = (2 (-2+rp) (9+9 rp \[Gamma][l]+rp^3 \[Gamma][l]^2 (1+\[CapitalLambda][l,rp])))/(rp^6 \[CapitalLambda][l,rp]^2);(*even potential*)
    )
  ];

  Coeff\[Psi]=((-2 (-2+rp) A+(-2+rp) ((-2+rp) rp DA+2 DB)+B (-4+rp^3 \[Omega]^2-rp^3 V))/(-2+rp)^3);
  Coeff\[Psi]p=((-2+rp) rp A+6 B-(-2+rp) rp DB)/(-2+rp)^2;

  dKdr=Coeff\[Psi] \[Psi]+ Coeff\[Psi]p  d\[Psi];

  Coeff\[Psi]2=((-2+rp) rp A+2 B)/(-2+rp)^2;
  Coeff\[Psi]p2=-((rp B)/(-2+rp));

  KK=Coeff\[Psi]2 \[Psi]+ Coeff\[Psi]p2  d\[Psi];

  Return[(dKdr+(I m KK)/rpdot[rp,rs,sr] (\[CapitalOmega]p[rs,rs]-
    \[CapitalOmega]p[rp,rs]))Exp[I m (\[CapitalOmega]p[rs,rs]tp[rp,rs,sr]-\[Phi]p[rp,rs,sr])]]

]


(* Radial integrand on branch sr, as a function of {w, r}, without the inverse Wronskian *)
Integrand\[Alpha]NoWronskian[l_,m_,rs_,sr_,homo\[Psi]_,d\[Psi]homo_]:=Function[{w,r},
  (sr) Hp[l,m,rs,w,r,sr,homo\[Psi],d\[Psi]homo] Exp[I tp[r,rs,sr](w-m \[CapitalOmega]p[rs,rs])]]


(* ::Section:: *)
(*Numerical integration*)


(* NIntegrate wrappers: time limit and several quadrature rules *)
NIntegrateWithTimeout[expr_,{var_,min_,max_},options___]:=Catch[TimeConstrained[NIntegrate[expr,
  {var,min,max},options,MaxRecursion->30],Timeout,Throw[Indeterminate]]]

IntegrateWithLevinRule[intC_,r1_,r2_,precision_]:=Module[{x,wp},
  wp=Max[precision,MachinePrecision];

  NIntegrate[intC[x],{x,r1,r2},
    Method->{"GlobalAdaptive",Method->{"LevinRule","Points"->Automatic,"MaxOrder"->\[Infinity]}},
    WorkingPrecision->wp,
    AccuracyGoal->Floor[wp/2],
    PrecisionGoal->Floor[wp/2]]
];

IntegrateWithDoubleExponential[intC_,r1_,r2_,precision_]:=Module[{rp,wp},
  wp=Max[precision,MachinePrecision];
  NIntegrateWithTimeout[intC[rp],{rp,r1,r2},
    Method->{"DoubleExponential","SymbolicProcessing"->False},
    WorkingPrecision->wp,
    AccuracyGoal->Floor[wp/2],
    PrecisionGoal->Floor[wp/2]]
]


(* ::Section:: *)
(*Amplitudes alpha^In and alpha^Up*)


(* Compute\[Alpha]In: numerical amplitude \[Alpha]^In(omega). Both branches are integrated between rs and ra
   (Levin rule on [rs, rmid], double-exponential rule on [rmid, ra], rmid = Min[rs+1/10, ra] as in Paper II). On failure or loss of
   precision the computation is repeated with 10 more digits (up to maxprecision); results below
   OrderOfMagnitude are set to 0. *)
Compute\[Alpha]In[l_,m_,rs_,omega_,precision_,invW_,OrderOfMagnitude_,omegathreshold_ : Infinity]:=Module[{maxprecision,
  ra,r0In,\[Omega],homo\[Psi]ineven,d\[Psi]homoineven,parity,tointegratep,tointegratem,
  homo\[Psi]inodd,d\[Psi]homoinodd,wp,val,res,rmid},
  maxprecision=60;

  If[omega==0,Return[0]];
  If[Abs[omega]>omegathreshold,Return[0]];

  ra=(2 rs)/(-4+rs);
  rmid=Min[rs+1/10,ra];
  r0In=ra;
  If[precision==MachinePrecision,
    \[Omega]=N[omega, precision],
    \[Omega]=N[omega, precision+5]];

  If[EvenQ[l + m],
    {homo\[Psi]ineven, d\[Psi]homoineven} = ZsolverIn[l, \[Omega], r0In][[1;;2]];
    parity="even";
    tointegratep=Function[r,Integrand\[Alpha]NoWronskian[l,m,rs,1,homo\[Psi]ineven,d\[Psi]homoineven][\[Omega],r]];
    tointegratem=Function[r,Integrand\[Alpha]NoWronskian[l,m,rs,-1,homo\[Psi]ineven,d\[Psi]homoineven][\[Omega],r]],
    {homo\[Psi]inodd, d\[Psi]homoinodd} = RWsolverIn[l, \[Omega], r0In][[1;;2]];
    parity="odd";
    tointegratep=Function[r,Integrand\[Alpha]NoWronskian[l,m,rs,1,homo\[Psi]inodd,d\[Psi]homoinodd][\[Omega],r]];
    tointegratem=Function[r,Integrand\[Alpha]NoWronskian[l,m,rs,-1,homo\[Psi]inodd,d\[Psi]homoinodd][\[Omega],r]]
  ];


  wp=If[precision==MachinePrecision,MachinePrecision,precision];


  If[precision<maxprecision,
    val=Quiet[Check[
      invW[omega](IntegrateWithLevinRule[tointegratem,rs,rmid,wp]+
        IntegrateWithLevinRule[tointegratep,rs,rmid,wp]+
        IntegrateWithDoubleExponential[tointegratem,rmid,ra,wp]+
        IntegrateWithDoubleExponential[tointegratep,rmid,ra,wp]),
      Compute\[Alpha]In[l,m,rs,omega,precision+10,invW,OrderOfMagnitude,omegathreshold]
    ]
    ]
    ,
    val=invW[omega](IntegrateWithLevinRule[tointegratem,rs,rmid,wp]+
      IntegrateWithLevinRule[tointegratep,rs,rmid,wp]+
      IntegrateWithDoubleExponential[tointegratem,rmid,ra,wp]+
      IntegrateWithDoubleExponential[tointegratep,rmid,ra,wp])
  ];

  If[(!NumericQ[val])||(Abs[Log[10,Abs[val]]]>wp-10 &&precision<maxprecision),
    Return[Compute\[Alpha]In[l,m,rs,omega,precision+10,invW,OrderOfMagnitude,omegathreshold]],
    res=If[Abs[val]>OrderOfMagnitude,val,0];
    Return[res]
  ]

]

(* Compute\[Alpha]Up: same as Compute\[Alpha]In with the Up solution, evaluated at r0Up = rs. *)
Compute\[Alpha]Up[l_,m_,rs_,omega_,precision_,invW_,OrderOfMagnitude_,omegathreshold_ : Infinity]:=Module[{maxprecision,
  ra,r0Up,\[Omega],homo\[Psi]upeven,d\[Psi]homoupeven,parity,tointegratep,tointegratem,
  homo\[Psi]upodd,d\[Psi]homoupodd,wp,val,res,rmid},
  If[omega==0,Return[0]];
  If[Abs[omega]>omegathreshold,Return[0]];

  maxprecision=80;

  ra=(2 rs)/(-4+rs);
  rmid=Min[rs+1/10,ra];
  r0Up=rs;
  If[precision==MachinePrecision,
    \[Omega]=N[omega,MachinePrecision],
    \[Omega]=N[omega,precision+5]];

  If[EvenQ[l + m],
    {homo\[Psi]upeven, d\[Psi]homoupeven} = ZsolverUp[l, \[Omega], r0Up][[1;;2]];
    parity="even";
    tointegratep=Function[r,Integrand\[Alpha]NoWronskian[l,m,rs,1,homo\[Psi]upeven,d\[Psi]homoupeven][\[Omega],r]];
    tointegratem=Function[r,Integrand\[Alpha]NoWronskian[l,m,rs,-1,homo\[Psi]upeven,d\[Psi]homoupeven][\[Omega],r]],
    {homo\[Psi]upodd, d\[Psi]homoupodd} = RWsolverUp[l, \[Omega], r0Up][[1;;2]];
    parity="odd";
    tointegratep=Function[r,Integrand\[Alpha]NoWronskian[l,m,rs,1,homo\[Psi]upodd,d\[Psi]homoupodd][\[Omega],r]];
    tointegratem=Function[r,Integrand\[Alpha]NoWronskian[l,m,rs,-1,homo\[Psi]upodd,d\[Psi]homoupodd][\[Omega],r]]
  ];

  wp=If[precision==MachinePrecision,MachinePrecision,precision];


  If[precision<maxprecision,
    val=Quiet[Check[
      invW[omega](IntegrateWithLevinRule[tointegratem,rs,rmid,wp]+
        IntegrateWithLevinRule[tointegratep,rs,rmid,wp]+
        IntegrateWithDoubleExponential[tointegratem,rmid,ra,wp]+
        IntegrateWithDoubleExponential[tointegratep,rmid,ra,wp]),
      Compute\[Alpha]Up[l,m,rs,omega,precision+10,invW,OrderOfMagnitude,omegathreshold]
    ]
    ]
    ,
    val=invW[omega](IntegrateWithLevinRule[tointegratem,rs,rmid,wp]+
      IntegrateWithLevinRule[tointegratep,rs,rmid,wp]+
      IntegrateWithDoubleExponential[tointegratem,rmid,ra,wp]+
      IntegrateWithDoubleExponential[tointegratep,rmid,ra,wp])
  ];

  If[(!NumericQ[val])||(Abs[Log[10,Abs[val]]]>wp-10 &&precision<maxprecision),
    Return[Compute\[Alpha]Up[l,m,rs,omega,precision+10,invW,OrderOfMagnitude,omegathreshold]],
    res=If[Abs[val]>OrderOfMagnitude,val,0];
    Return[res]
  ]

]


(* ::Section:: *)
(*Frequency band*)


(* findThreshold: linear scan for the frequency beyond which computeFn returns 0 (negligible amplitude). *)
findThreshold[l_, m_, rs_, sign\[Omega]_, computeFn_, orderOfMag_] :=Module[
  {omegatable,step = 1, idx = 1, thisw, found = False, cutoff = sign\[Omega]*Infinity},

  omegatable=If[sign\[Omega]>0,
    Range[m \[CapitalOmega]p[rs,rs]+(m \[CapitalOmega]p[rs,rs])/40,\[Omega]Cutoff,(\[Omega]Cutoff-m \[CapitalOmega]p[rs,rs])/40],
    Reverse[Range[-\[Omega]Cutoff,-m \[CapitalOmega]p[rs,rs],(\[Omega]Cutoff-m \[CapitalOmega]p[rs,rs])/40]]
  ];

  While[idx <= Length[omegatable] && !found,

    thisw = omegatable[[idx]];
    If[computeFn[l, m, rs, thisw, defaultprecision, inverseWronskian, orderOfMag,
      Infinity] === 0,found = True; cutoff = omegatable[[Min[idx+1,Length[omegatable]]]]];
    idx += step;
    step=Max[step-1,1]
  ];

  Return[cutoff]
]


(* ::Section:: *)
(*Public wrappers*)


(* Time limit of NIntegrateWithTimeout *)
Timeout := $HomoclinicTimeout;

HomoclinicOmegaStar[rs_] := \[CapitalOmega]p[rs, rs];

HomoclinicAlphaIn[l_, m_, rs_, omega_, precision_, invW_, orderOfMagnitude_, omegaThreshold_ : Infinity] :=
  Compute\[Alpha]In[l, m, rs, omega, precision, invW, orderOfMagnitude, omegaThreshold];

HomoclinicAlphaUp[l_, m_, rs_, omega_, precision_, invW_, orderOfMagnitude_, omegaThreshold_ : Infinity] :=
  Compute\[Alpha]Up[l, m, rs, omega, precision, invW, orderOfMagnitude, omegaThreshold];

HomoclinicAlphaResonant[l_, m_, rs_, radiation : "In" | "Up"] := \[Alpha]s[l, m, rs, radiation, "homoclinic"];

(* findThreshold reads the frequency cutoff, the working precision and the inverse Wronskian
   from \[Omega]Cutoff, defaultprecision and inverseWronskian, as in the production scripts. *)
HomoclinicThreshold[l_, m_, rs_, sign_, radiation : "In" | "Up", orderOfMagnitude_, omegaCut_, precision_, invW_] :=
  Block[{\[Omega]Cutoff = omegaCut, defaultprecision = precision, inverseWronskian = invW},
    findThreshold[l, m, rs, sign, If[radiation === "In", Compute\[Alpha]In, Compute\[Alpha]Up], orderOfMagnitude]];


End[];

EndPackage[];
