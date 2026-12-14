(* ::Package:: *)

(* :Title: CriticalPlungeAlpha *)
(* :Context: CriticalPlungeAlpha` *)
(* :Summary:
     Fourier amplitude alpha^In(omega) of the Regge-Wheeler-Zerilli master function sourced by a
     particle on the critical plunge of eccentricity e (Paper II): the particle leaves the unstable
     circular orbit rs = (6+2e)/(1+e) and falls into the black hole; t_p = phi_p = 0 at r = 3M.
     e = 0 (rs = 6) is the plunge from the ISCO. Units G = c = M = 1.
     The orbit reaches the horizon, so the rescaled homogeneous solutions and sources are used
     (Ares = A/(rp-2)^2, Bres = B/(rp-2)^3); only the In solution is needed.
     The definitions are those of the production script ComputeCritical.wls; the public
     functions are defined at the end.
*)

BeginPackage["CriticalPlungeAlpha`", {"HSCSolverHomogeneousRWZ`", "InverseWronskian`"}];

CriticalPlungeAlphaIn::usage =
  "CriticalPlungeAlphaIn[l, m, rs, omega, precision, invW, orderOfMagnitude, omegaThreshold] gives alpha^In(omega) \
for the critical plunge from rs. invW is the inverse Wronskian, a function of omega (see OneOver2iwAinDataFunction). \
The radial integral from rs to the horizon is split into sub-intervals (Levin rule away from the horizon, \
double-exponential rule near it). If an integration fails or loses precision it is repeated with 10 more digits, \
up to 40. The result is 0 for omega = 0, for |omega| > omegaThreshold (default Infinity) and when \
|alpha| <= orderOfMagnitude.";

CriticalPlungeAlphaResonant::usage =
  "CriticalPlungeAlphaResonant[l, m, rs] gives the closed-form amplitude alpha^In at the resonant frequency \
|m| Omega_star. It sets the negligibility threshold of the spectrum.";

CriticalPlungeOmegaStar::usage =
  "CriticalPlungeOmegaStar[rs] gives Omega_star = rs^(-3/2), the frequency of the unstable circular orbit.";

CriticalPlungeThreshold::usage =
  "CriticalPlungeThreshold[l, m, rs, sign, orderOfMagnitude, omegaCut, precision, invW] gives the frequency beyond \
which alpha^In falls below orderOfMagnitude: steps of 3/4 from sign*(m Omega_star + 1) towards sign*omegaCut \
bracket the threshold, which is then refined by bisection to 1/10. Each evaluation is limited to $CriticalPlungeTimeout seconds. \
Returns sign*Infinity if no threshold is found before the cutoff.";

$CriticalPlungeTimeout::usage =
  "$CriticalPlungeTimeout is the time limit in seconds of each numerical integration (default 300). An integration \
that exceeds it gives Indeterminate and is repeated at higher precision.";

Begin["`Private`"];

$CriticalPlungeTimeout = 300;


(* ::Section:: *)
(*Constants and angular functions*)


(* Units: G = c = M = 1. *)
M=1;

g[rp_,rs_]:=Sqrt[4-rs(1-2/rp)]
\[CapitalGamma]s[rs_]:=Sqrt[(rs-3)/(rs(6-rs))];

(* Y_lm and its theta-derivative at theta = pi/2, phi = 0 *)
Ylm=Function[{l,m}, SphericalHarmonicY[l,m,\[Pi]/2,0]];
D\[Theta]Ylm=Function[{l,m}, D[SphericalHarmonicY[l,m,\[Theta],0],\[Theta]]/.{\[Theta]-> \[Pi]/2}];

\[Gamma][l_]:=((l+2)(l-1))/2
\[CapitalLambda][l_,rG_]:=\[Gamma][l]+(3M)/rG
(* Tortoise coordinate r* = r + 2 Log[(r-2)/2] *)
rtorfun[r_]:=2Log[(r-2)/2]+r;


(* ::Section:: *)
(*Geodesic*)


(* rpdot(rp, rs): dr/dt along the critical plunge. *)
rpdot[rp_,rs_]:=((rp-rs) (rp-2) g[rp,rs])/((rs-2) rp^2);

(* Omega_p = d(phi)/dt, always positive; Omega_p(rs, rs) = rs^(-3/2). *)
\[CapitalOmega]p[rp_,rs_]:=(rs^(3/2) (-2+rp))/((-2+rs) rp^3);(*always positive*)

(* phi_p(rp, rs): azimuthal angle, with phi_p = 0 at r = 3M. The rs >= 6 branch is the
   ISCO limit rs = 6 (e = 0). *)
\[Phi]p[rp_,rs_]:=If[
  rs<6,
  2 Sqrt[-(rs/(-6+rs))] ArcTanh[Sqrt[3] Sqrt[(-6+rs)/(-12+rs)]]-2 Sqrt[-(rs/(-6+rs))] ArcTanh[Sqrt[((-6+rs) rp)/(rs (-2+rp)-4 rp)]],
  2Sqrt[3]-2 Sqrt[3] Sqrt[-(rp/(-6+rp))]];


(* t_p(rp, rs): coordinate time, with t_p = 0 at r = 3M (same two branches as phi_p) *)
tp[rp_,rs_]:=Module[{t0},
  If[rs<6,

    t0=-((Sqrt[36-3 rs] (-2+rs))/(-4+rs))+4 ArcCoth[2/Sqrt[4-rs/3]]+(2 (-2+rs) (8+rs-rs^2) ArcTan[Sqrt[(4-rs/3)/(-4+rs)]])/(-4+rs)^(3/2);

    -t0+(\[Phi]p[rp,rs]/\[CapitalOmega]p[rs,rs]+4 ArcCoth[2/g[rp,rs]]
      +(2 (rs-2) (8+rs-rs^2))/(rs-4)^(3/2)*ArcTan[g[rp,rs]/Sqrt[rs-4]]
      -rp (rs-2)/(rs-4) g[rp,rs]
    ),
    -11 Sqrt[2] \[Pi]+2 Sqrt[2] (21+18 I Sqrt[rp/(-6+rp)]-Sqrt[-((-6+rp) rp)])-4 ArcCoth[Sqrt[2]]+
    44 Sqrt[2] ArcSin[Sqrt[rp]/Sqrt[6]]+4 ArcTanh[Sqrt[-(1/2)+3/rp]]
  ]
]

(* phi0(rs, sr, orbit): phase constant used in \[Alpha]s, for orbit = "plunge" or "homoclinic"
   (sr = +1/-1 selects the branch of the homoclinic orbit). *)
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


(* Rescaled source coefficients Ares = A/(rp-2)^2, Bres = B/(rp-2)^3, DAres = A'/(rp-2), DBres = B'/(rp-2)^2 (odd parity: Regge-Wheeler, even parity: Zerilli; the prefix D denotes the radial derivative). *)
Boddres[l_,m_,rs_,rp_]:=(16 \[Pi] rs^2 (rs^2+(-3+rs) rp^2) D\[Theta]Ylm[l,m])/(l (1+l) Sqrt[-3+rs] (-2+rs)^2 rp^6 \[Gamma][l]);
DBoddres[l_,m_,rs_,rp_]:=-((16 \[Pi] rs^2 (-8 rp^2 (-3+rs)+rp^3 (-3+rs)-12 rs^2+
  3 rp rs^2) D\[Theta]Ylm[l,m])/(l (1+l) rp^7 Sqrt[-3+rs] (-2+rs)^2 \[Gamma][l]));

Bevenres[l_,m_,rs_,rp_]:=(8 \[Pi] rs (rs^2+(-3+rs) rp^2) Ylm[l,m])/((-2+rs) Sqrt[(-3+rs) rs] rp^4 (1+\[Gamma][l]) (3+rp \[Gamma][l]));
DBevenres[l_,m_,rs_,rp_]:=-((8 \[Pi] rs Ylm[l,m] (3 (-4 rp^2 (-3+rs)-rp^3 (-3+rs)-8 rs^2+rp rs^2)-
  2 rp (3 rp^2 (-3+rs)+5 rs^2-rp rs^2) \[Gamma][l]))/(rp^5 (-2+rs) Sqrt[(-3+rs) rs] (1+\[Gamma][l]) (3+rp \[Gamma][l])^2));


Aoddres[l_,m_,rs_,rp_]:=(16 \[Pi] rs (-8 rp^3+5 rs rp^2 (3+rp)-rs^2 rp^2 (5+rp)+
  rs^3 (-7+2 rp)) D\[Theta]Ylm[l,m])/(l (1+l) Sqrt[-3+rs] (-2+rs)^2 rp^7 \[Gamma][l])+I (16 m \[Pi] rs^(5/2) (rs-rp) Sqrt[(rp (-rs (-2+rp)+4 rp))/(-3+rs)] D\[Theta]Ylm[l,m])/(l (1+l) (-2+rs)^2 rp^7 \[Gamma][l]);

DAoddres[l_,m_,rs_,rp_]:=(16 \[Pi] rs ((I m rp rs^(3/2) (-3 rp^3 (-4+rs)+rp (26-21 rs) rs+26 rs^2+
  rp^2 (-40+rs+4 rs^2)))/((-3+rs) Sqrt[(rp (-rp (-4+rs)+2 rs))/(-3+rs)])+
  1/Sqrt[-3+rs] (-98 rs^3+59 rp rs^3+2 rp^4 (8+(-5+rs) rs)-2 rp^2 rs (-75+rs (25+4 rs))+
    rp^3 (-64+rs (-5+7 rs)))) D\[Theta]Ylm[l,m])/(l (1+l) rp^8 (-2+rs)^2 \[Gamma][l]);

Aevenres[l_,m_,rs_,rp_]:=1/((-2+rs) rp^5) 8 \[Pi] Sqrt[(-3+rs) rs] Ylm[l,m] (-((2 (l+l^2-2 m^2) rs^2 Gamma[-1+l])/((-3+rs) Gamma[3+l]))-
  ((3 (rs^2 rp^2-8 rp^3+rs^3 (3+rp)+rs rp^2 (-3+2 rp)))/((-3+rs) rs)+rp \[Gamma][l] ((8 rs^2)/(-3+rs)+
    rp^2 (6+rp)+
    ((rs^2 rp)/(-3+rs)+rp^3) \[Gamma][l]))/((1+\[Gamma][l]) (3+rp \[Gamma][l])^2))+I (32 m \[Pi] rs (rs-rp) Sqrt[(-rs (-2+rp)+4 rp)/(-3+rs)] Ylm[l,m])/(l (1+l) (-2+rs) rp^(9/2) (3+rp \[Gamma][l]));

DAevenres[l_,m_,rs_,rp_]:=(8 I \[Pi] Ylm[l,m] (2 rp Sqrt[(-rp (-4+rs)+2 rs)/(-3+rs)] (3+rp \[Gamma][l]) (4 m (-3+rs) rs^2 (-rp+rs) Sqrt[(rp (-rp (-4+rs)+2 rs))/(-3+rs)] Gamma[3+l] (1+\[Gamma][l]) (3+rp \[Gamma][l])+
  I l (1+l) Sqrt[(-3+rs) rs] (2 (l+l^2-2 m^2) rs^3 Gamma[-1+l] (1+\[Gamma][l]) (3+rp \[Gamma][l])^2-
    Gamma[3+l] (-6 rp^3 (-4+rs)-3 rp^2 (-3+rs) rs-9 rs^3-3 rp rs^3+rp rs \[Gamma][l] (-rp^2 (6+rp) (-3+rs)-8 rs^2+(-rp^3 (-3+rs)-rp rs^2) \[Gamma][l]))))+
  I (2-rp) (4 I m rp^(3/2) (rp-rs) rs^2 (-rp (-4+rs)+2 rs) Gamma[3+l] \[Gamma][l] (1+\[Gamma][l]) (3+rp \[Gamma][l])+
    4 I m rp^(3/2) (rp (-4+rs)-2 rs) rs^2 Gamma[3+l] (1+\[Gamma][l]) (3+rp \[Gamma][l])^2+
    2 I m rp^(3/2) (rp-rs) (-4+rs) rs^2 Gamma[3+l] (1+\[Gamma][l]) (3+rp \[Gamma][l])^2+
    18 I m Sqrt[rp] (rp-rs) rs^2 (-rp (-4+rs)+2 rs) Gamma[3+l] (1+\[Gamma][l]) (3+rp \[Gamma][l])^2+
    l (1+l) rp Sqrt[rs (-rp (-4+rs)+2 rs)] Gamma[3+l] (-9 (6 rp^2 (-4+rs)+2 rp (-3+rs) rs+rs^3)-
      3 (18 rp^2 (-3+rs) rs+2 rs^3-rp rs^3+2 rp^3 (-4-5 rs+2 rs^2)) \[Gamma][l]+
      2 rp rs (-9 rp^2 (-3+rs)-rp^3 (-3+rs)+rs^2) \[Gamma][l]^2-2 rp^4 (-3+rs) rs \[Gamma][l]^3)+
    5 l (1+l) Sqrt[rs (-rp (-4+rs)+2 rs)] (3+rp \[Gamma][l]) (2 (l+l^2-2 m^2) rs^3 Gamma[-1+l] (1+\[Gamma][l]) (3+rp \[Gamma][l])^2-
      Gamma[3+l] (-6 rp^3 (-4+rs)-
        3 rp^2 (-3+rs) rs-9 rs^3-3 rp rs^3+
        rp rs \[Gamma][l] (-rp^2 (6+rp) (-3+rs)-8 rs^2+
          (-rp^3 (-3+rs)-rp rs^2) \[Gamma][l]))))))/(l (1+l) rp^6 (-2+rs) rs Sqrt[(-3+rs) (-rp (-4+rs)+2 rs)] Gamma[3+l] (1+\[Gamma][l]) (3+rp \[Gamma][l])^3);

(* Non-rescaled source coefficients (Aodd = (rp-2)^2 Aoddres, Bodd = (rp-2)^3 Boddres, etc.) *)
Aodd[l_,m_,rs_,rp_]:=(16 \[Pi] (-2+rp)^2 rs (I m Sqrt[-((rp (rp (-4+rs)-2 rs))/(-3+rs))] rs^(3/2) (-rp+rs)+(-8 rp^3+
  5 rp^2 (3+rp) rs-rp^2 (5+rp) rs^2+
  (-7+2 rp) rs^3)/Sqrt[-3+rs]) D\[Theta]Ylm[l,m])/(l (1+l) rp^7 (-2+rs)^2 \[Gamma][l]);

Aeven[l_,m_,rs_,rp_]:=(8 \[Pi] (-2+rp)^2 Ylm[l,m] ((4 I m rs (-rp+rs) Sqrt[(rp (-rp (-4+rs)+2 rs))/(-3+rs)])/(l (1+l) (3+rp \[Gamma][l]))+
  Sqrt[(-3+rs) rs] (-((2 (l+l^2-2 m^2) rs^2 Gamma[-1+l])/((-3+rs) Gamma[3+l]))-
    ((3 (2 rp^3 (-4+rs)+rp^2 (-3+rs) rs+3 rs^3+rp rs^3))/((-3+rs) rs)+rp \[Gamma][l] (rp^2 (6+rp)+
      (8 rs^2)/(-3+rs)+
      (rp^3+(rp rs^2)/(-3+rs)) \[Gamma][l]))/((1+\[Gamma][l]) (3+rp \[Gamma][l])^2))))/(rp^5 (-2+rs));

Beven[l_,m_,rs_,rp_]:=(8 \[Pi] (-2+rp)^3 rs (rp^2 (-3+rs)+rs^2) Ylm[l,m])/(rp^4 (-2+rs) Sqrt[(-3+rs) rs] (1+\[Gamma][l]) (3+rp \[Gamma][l]));
Bodd[l_,m_,rs_,rp_]:=(16 \[Pi] (-2+rp)^3 rs^2 (rp^2 (-3+rs)+rs^2) D\[Theta]Ylm[l,m])/(l (1+l) rp^6 Sqrt[-3+rs] (-2+rs)^2 \[Gamma][l]);


(* ::Section:: *)
(*Homogeneous solution*)


(* RmInres: rescaled In solution at r0In (Zerilli for l+m even, Regge-Wheeler for l+m odd),
   returned as {Rres, dRres, rin}. *)
RmInresAndItsDerivative[l_,m_,rs_,\[Omega]_]:=Module[{r0In,rin,
  Rres,dRres},

  r0In=6;

  If[EvenQ[l + m],
    Return[ZsolverInres[l, \[Omega], r0In]],
    Return[RWsolverInres[l, \[Omega], r0In]]
  ];
  (*typically, rin=2.04*)
  (*output={Rres, dRres,rin}*)
]


(* ::Section:: *)
(*Kernels K and resonant amplitude*)


(* K functions (not rescaled), built from the homogeneous solution and the sources A, B,
   for each parity and for the In/Up solutions. *)
KOddIn[l_,m_,rs_,w_,rp_,homo\[Psi]in_,d\[Psi]homoin_]:=Module[{\[Psi]in,d\[Psi]in},
  {\[Psi]in,d\[Psi]in}={homo\[Psi]in[rp],d\[Psi]homoin[rp]};

  (rp/(rp-2)*\[Psi]in*(Aodd[l,m,rs,rp])+(-(d\[Psi]in /(rp-2))rp+ (2 \[Psi]in)/(rp-2)^2)Bodd[l,m,rs,rp])
];

KEvenIn[l_,m_,rs_,w_,rp_,homo\[Psi]in_,d\[Psi]homoin_]:=Module[{\[Psi]in,d\[Psi]in},
  {\[Psi]in,d\[Psi]in}={homo\[Psi]in[rp],d\[Psi]homoin[rp]};

  (rp/(rp-2)*\[Psi]in*Aeven[l,m,rs,rp]+(-(d\[Psi]in /(rp-2))rp+ (2 \[Psi]in)/(rp-2)^2)Beven[l,m,rs,rp])
];

KOddUp[l_,m_,rs_,w_,rp_,homo\[Psi]up_,d\[Psi]homoup_]:=Module[{\[Psi]up,d\[Psi]up},
  {\[Psi]up,d\[Psi]up}={homo\[Psi]up[rp],d\[Psi]homoup[rp]};

  (rp/(rp-2)*\[Psi]up*Aodd[l,m,rs,rp]+(-(d\[Psi]up /(rp-2))rp+ (2 \[Psi]up)/(rp-2)^2)Bodd[l,m,rs,rp])
];

KEvenUp[l_,m_,rs_,w_,rp_,homo\[Psi]up_,d\[Psi]homoup_]:=Module[{\[Psi]up,d\[Psi]up},
  {\[Psi]up,d\[Psi]up}={homo\[Psi]up[rp],d\[Psi]homoup[rp]};

  (rp/(rp-2)*\[Psi]up*Aeven[l,m,rs,rp]+(-(d\[Psi]up /(rp-2))rp+ (2 \[Psi]up)/(rp-2)^2)Beven[l,m,rs,rp])
]

(* \[Alpha]s: closed-form amplitude at the resonant frequency omega_s = |m| \[CapitalOmega]p(rs,rs);
   used to set the negligibility threshold and to check Compute\[Alpha]In. *)
\[Alpha]s[l_,m_,rs_,PART_,orbit_]:=Module[{\[CapitalOmega]s,\[Omega]s,homo\[Psi]ineven,d\[Psi]homoineven,homo\[Psi]inodd
  ,d\[Psi]homoinodd,homo\[Psi]upeven,d\[Psi]homoupeven,homo\[Psi]upodd,d\[Psi]homoupodd
  ,Ks1,Ks2,r0In,r0Up,PHI01,PHI02,PHI0,\[Alpha]s,invWs,inverseWronskian},

  r0In=6;
  r0Up=4;
  \[CapitalOmega]s=\[CapitalOmega]p[rs,rs];
  \[Omega]s=Abs[m] \[CapitalOmega]s;

  inverseWronskian=OneOver2iwAinDataFunction[l];
  invWs=inverseWronskian[\[Omega]s];


  If[PART=="In"&&orbit=="plunge",
    If[EvenQ[l+Abs[m]],
      {homo\[Psi]ineven, d\[Psi]homoineven} = ZsolverIn[l, N[\[Omega]s,30], r0In][[1;;2]];
      Ks1=KEvenIn[l,Abs[m],rs,\[Omega]s,rs,homo\[Psi]ineven,d\[Psi]homoineven],
      {homo\[Psi]inodd, d\[Psi]homoinodd} = RWsolverIn[l, N[\[Omega]s,30], r0In][[1;;2]];
      Ks1=KOddIn[l,Abs[m],rs,\[Omega]s,rs,homo\[Psi]inodd,d\[Psi]homoinodd];
    ]
  ];

  If[PART=="Up"&&orbit=="plunge",
    If[EvenQ[l+Abs[m]],
      {homo\[Psi]upeven, d\[Psi]homoupeven} = ZsolverUp[l, N[\[Omega]s,30], r0Up][[1;;2]];
      Ks1=KEvenUp[l,Abs[m],rs,\[Omega]s,rs,homo\[Psi]upeven,d\[Psi]homoupeven],
      {homo\[Psi]upodd, d\[Psi]homoupodd} = RWsolverUp[l, N[\[Omega]s,30], r0Up][[1;;2]];
      Ks1=KOddUp[l,Abs[m],rs,\[Omega]s,rs,homo\[Psi]upodd,d\[Psi]homoupodd];
    ]
  ];


  If[orbit=="plunge",
    PHI0=\[Phi]0[rs,1,orbit];

    \[Alpha]s=-Ks1 invWs Exp[-I Abs[m] PHI0]
  ];

  Return[\[Alpha]s]
]


(* ::Section:: *)
(*Integrand*)


(* dH: rescaled integrand D[H,r] at radius rp (see the definition of Hp above), for the
   rescaled homogeneous solution Rres and its derivative dRres. *)
dH[l_,m_,rs_,\[Omega]_,rp_,Rres_,dRres_]:=Module[{\[Psi],d\[Psi],\[Sigma],A,DA,B,DB,V,KK,dKdr,Coeff\[Psi],Coeff\[Psi]p,Coeff\[Psi]2,Coeff\[Psi]p2},

  \[Sigma]=1;
  {\[Psi],d\[Psi]}={Rres[rp],dRres[rp]}; (*Rres is the rescaled homogeneous solution (Rpres or Rmres); dRres is its derivative.*)

  If[EvenQ[l+m],
    V=(2 (-2+rp) (9+9 rp \[Gamma][l]+rp^3 \[Gamma][l]^2 (1+\[CapitalLambda][l,rp])))/(rp^6 \[CapitalLambda][l,rp]^2);(*even potential*)
    A=Aevenres[l,m,rs,rp];
    DA=DAevenres[l,m,rs,rp];
    B=Bevenres[l,m,rs,rp];
    DB=DBevenres[l,m,rs,rp];
    ,
    V=((-2+rp) (-6+l rp+l^2 rp))/rp^4;(*odd potential*)
    A=Aoddres[l,m,rs,rp];
    DA=DAoddres[l,m,rs,rp];
    B=Boddres[l,m,rs,rp];
    DB=DBoddres[l,m,rs,rp];
  ];


  Coeff\[Psi]=((-2-I rp^2 \[Sigma] \[Omega]) A+rp DA+2 DB+I rp^2 \[Sigma] \[Omega] DB+B (-4-6 I rp \[Sigma] \[Omega]+rp^3 \[Omega]^2-rp^3 V));
  Coeff\[Psi]p=(-2+rp) (rp A+6 B-rp DB);

  dKdr=Coeff\[Psi] \[Psi]+ Coeff\[Psi]p  d\[Psi];

  Coeff\[Psi]2=(-2+rp) (rp A+(2+I \[Sigma] rp^2 \[Omega]) B);
  Coeff\[Psi]p2=-(-2+rp)^2 rp B;
  KK=Coeff\[Psi]2 \[Psi]+ Coeff\[Psi]p2  d\[Psi];


  Return[(dKdr+(I m KK)/rpdot[rp,rs] (\[CapitalOmega]p[rs,rs]-\[CapitalOmega]p[rp,rs]))Exp[I m (\[CapitalOmega]p[rs,rs]tp[rp,rs]-\[Phi]p[rp,rs])]]
]

(* Radial integrand of alpha^In as a function of {w, r}, without the inverse Wronskian (applied in Compute\[Alpha]In). *)
Integrand\[Alpha]mNoWronskian[l_,m_,rs_,Rresm_,dRresm_]:=Function[{w,r},
  dH[l,m,rs,w,r,Rresm,dRresm] Exp[-I w rtorfun[r]] Exp[I tp[r,rs](w-m \[CapitalOmega]p[rs,rs])]]


(* ::Section:: *)
(*Numerical integration*)


(* NIntegrate with a time limit: returns Indeterminate after Timeout seconds. *)
NIntegrateWithTimeout[expr_,{var_,min_,max_},options___]:=Catch[TimeConstrained[NIntegrate[expr,
  {var,min,max},options,MaxRecursion->30],Timeout,Throw[Indeterminate]]]

(* Levin rule for oscillatory integrands *)
IntegrateWithLevinRule[intC_,r1_,r2_,precision_]:=Module[{x,wp},
  wp=Max[precision,MachinePrecision];

  NIntegrate[intC[x],{x,r1,r2},
    Method->{"GlobalAdaptive",Method->{"LevinRule","Points"->Automatic,"MaxOrder"->\[Infinity]}},
    WorkingPrecision->wp,
    AccuracyGoal->Floor[wp/2],
    PrecisionGoal->Floor[wp/2]]
];

(* Double-exponential rule, used near the horizon *)
IntegrateWithDoubleExponential[intC_,r1_,r2_,precision_]:=Module[{rp,wp},
  wp=Max[precision,MachinePrecision];
  NIntegrate[intC[rp],{rp,r1,r2},
    Method->{"DoubleExponential","SymbolicProcessing"->False},
    WorkingPrecision->wp,
    AccuracyGoal->Floor[wp/2],
    PrecisionGoal->Floor[wp/2]]
]


(* ::Section:: *)
(*Amplitude alpha^In*)


(* Compute\[Alpha]In: numerical amplitude \[Alpha]^In(omega). The radial integral from rs to the horizon is
   split into sub-intervals (Levin rule away from the horizon, double-exponential rule near it) and
   multiplied by the inverse Wronskian. On failure or loss of precision the computation is repeated
   with 10 more digits (up to maxprecision); results below OrderOfMagnitude are set to 0. *)
Compute\[Alpha]In[l_,m_,rs_,omega_,precision_,invW_,OrderOfMagnitude_,omegathreshold_ : Infinity]:=Module[
  {maxprecision,ra,r0In,\[Omega],Rresm,dRresm,parity,tointegratep,tointegratem,homo\[Psi]inodd,d\[Psi]homoinodd,wp,val,res,rin},

  maxprecision=40;

  If[omega==0,Return[0]];
  If[Abs[omega]>omegathreshold,Return[0]];

  If[precision==MachinePrecision,
    \[Omega]=N[omega, precision],
    \[Omega]=N[omega, precision+5]];


  {Rresm,dRresm,rin}=RmInresAndItsDerivative[l,m,rs,\[Omega]];


  tointegratep=Function[r,0];
  tointegratem=Function[r,Integrand\[Alpha]mNoWronskian[l,m,rs,Rresm,dRresm][\[Omega],r]];

  If[EvenQ[l + m],parity="even",parity="odd"];
  wp=If[precision <=MachinePrecision,MachinePrecision,precision];


  If[5999/1000<=rs<=6,
    If[precision<maxprecision,
      val=Quiet[Check[
        invW[omega](IntegrateWithLevinRule[tointegratem,rs,599/100,wp]+
          IntegrateWithLevinRule[tointegratem,599/100,5,wp]+
          IntegrateWithLevinRule[tointegratem,5,4,wp]+
          IntegrateWithLevinRule[tointegratem,4,3,wp]+
          IntegrateWithDoubleExponential[tointegratem,3,rin,wp]+
          IntegrateWithDoubleExponential[tointegratem,rin,2,wp]),
        Compute\[Alpha]In[l,m,rs,omega,precision+10,invW,OrderOfMagnitude,omegathreshold]
      ]
      ]
      ,
      val=invW[omega](IntegrateWithLevinRule[tointegratem,rs,599/100,wp]+
        IntegrateWithLevinRule[tointegratem,599/100,5,wp]+
        IntegrateWithLevinRule[tointegratem,5,4,wp]+
        IntegrateWithLevinRule[tointegratem,4,3,wp]+
        IntegrateWithDoubleExponential[tointegratem,3,rin,wp]+
        IntegrateWithDoubleExponential[tointegratem,rin,2,wp])
    ]
  ];



  If[rs<5999/1000,
    If[precision<maxprecision,
      val=Quiet[Check[
        invW[omega](IntegrateWithLevinRule[tointegratem,rs,4,wp]+
          IntegrateWithDoubleExponential[tointegratem,4,3,wp]+
          IntegrateWithDoubleExponential[tointegratem,3,rin,wp]+
          IntegrateWithDoubleExponential[tointegratem,rin,2,wp]),
        Compute\[Alpha]In[l,m,rs,omega,precision+10,invW,OrderOfMagnitude,omegathreshold]
      ]
      ]
      ,
      val=invW[omega](IntegrateWithLevinRule[tointegratem,rs,4,wp]+
        IntegrateWithDoubleExponential[tointegratem,4,3,wp]+
        IntegrateWithDoubleExponential[tointegratem,3,rin,wp]+
        IntegrateWithDoubleExponential[tointegratem,rin,2,wp])
    ]
  ];

  If[(!NumericQ[val])||(Abs[Log[10,Abs[val]]]>wp-10 &&precision<maxprecision),
    Return[Compute\[Alpha]In[l,m,rs,omega,precision+10,invW,OrderOfMagnitude,omegathreshold]],
    res=If[Abs[val]>OrderOfMagnitude,val,0];
    Return[res]
  ]
]


(* ::Section:: *)
(*Frequency band*)


(* findThresholddicho: frequency beyond which computeFn returns 0 (negligible amplitude).
   Bracketing in steps of 3/4 starting from m \[CapitalOmega]p(rs,rs)+1, then bisection down to tol.
   Returns signOmega*Infinity if no threshold is found below the cutoff. *)
findThresholddicho[l_, m_, rs_, sign\[Omega]_, computeFn_, orderOfMag_,tol_:10^-1]:=
Module[
  {w0, wStart, wEnd,left, right, mid,fLeft, fRight, fMid,step},

  w0 = m \[CapitalOmega]p[rs, rs]+1;

  If[sign\[Omega] > 0,
    wStart = w0;
    wEnd = \[Omega]Cutoff;
    step = 1;,
    wStart = -w0;
    wEnd = -\[Omega]Cutoff;
    step = -1;
  ];

  (* First bound *)
  left = wStart;
  fLeft = TimeConstrained[computeFn[l, m, rs, left,defaultprecision,inverseWronskian,orderOfMag,Infinity],Timeout,1];


  (* Search for the interval containing the threshold *)
  While[
    step (wEnd - left) > 0,

    right =
    If[step > 0,
      Min[left + 3/4, wEnd],
      Max[left - 3/4, wEnd]
    ];

    fRight = TimeConstrained[computeFn[l, m, rs, right,defaultprecision,inverseWronskian,orderOfMag,Infinity],Timeout,1];


    If[
      (step > 0 && fLeft =!= 0 && fRight === 0) ||
      (step < 0 && fLeft =!= 0 && fRight === 0),

      Break[];
    ];

    left = right;
    fLeft = fRight;
  ];

  If[step (wEnd - left) <= 0,
    Return[step Infinity];
  ];

  (* Bisection *)

  While[Abs[right - left] > tol,

    mid = (left + right)/2;


    fMid = TimeConstrained[computeFn[l, m, rs, mid,defaultprecision,inverseWronskian,orderOfMag,Infinity],Timeout,1];

    If[fMid === 0,
      right = mid,
      left = mid
    ];
  ];

  right
]


(* ::Section:: *)
(*Public wrappers*)


(* Time limit of NIntegrateWithTimeout *)
Timeout := $CriticalPlungeTimeout;

CriticalPlungeOmegaStar[rs_] := \[CapitalOmega]p[rs, rs];

CriticalPlungeAlphaIn[l_, m_, rs_, omega_, precision_, invW_, orderOfMagnitude_, omegaThreshold_ : Infinity] :=
  Compute\[Alpha]In[l, m, rs, omega, precision, invW, orderOfMagnitude, omegaThreshold];

CriticalPlungeAlphaResonant[l_, m_, rs_] := \[Alpha]s[l, m, rs, "In", "plunge"];

(* findThresholddicho reads the frequency cutoff, the working precision and the inverse Wronskian
   from \[Omega]Cutoff, defaultprecision and inverseWronskian, as in the production script. *)
CriticalPlungeThreshold[l_, m_, rs_, sign_, orderOfMagnitude_, omegaCut_, precision_, invW_] :=
  Block[{\[Omega]Cutoff = omegaCut, defaultprecision = precision, inverseWronskian = invW},
    findThresholddicho[l, m, rs, sign, Compute\[Alpha]In, orderOfMagnitude]];


End[];

EndPackage[];
