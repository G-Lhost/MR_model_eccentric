(* ::Package:: *)

(* ::Title:: *)
(*Geodesics and sources: homoclinic orbit and critical plunge*)


(* Equatorial geodesics of Schwarzschild (M = 1) that asymptote to the unstable circular
   orbit r_star = (6 + 2 e_star)/(1 + e_star) (Paper II, Sec. II), and the Regge-Wheeler-Zerilli
   source coefficients A, B entering the kernels K.

   Conventions: rs is r_star; sr labels the radial branch.
     homoclinic orbit: rs < r < ra = 2 rs/(rs - 4), t = phi = 0 at the apoapsis ra,
                       sr = +1 on the outgoing branch (t < 0), sr = -1 on the ingoing branch (t > 0);
     critical plunge:  2 < r < rs, t = phi = 0 at the light ring r = 3 (sr = +1 only). *)


BeginPackage["Geodesics`"]


(* ::Chapter:: *)
(*Public interface*)


(* ===== Constants and utilities ===== *)

g::usage = "g[rp, rs] = Sqrt[4 - rs (1 - 2/rp)], which appears in the closed-form trajectories.";
\[CapitalGamma]s::usage = "\[CapitalGamma]s[rs] = Sqrt[(rs - 3)/(rs (6 - rs))], the \[CapitalGamma]_star of Paper II.";
Ylm::usage = "Ylm[l, m] = Y_lm(\[Pi]/2, 0).";
D\[Theta]Ylm::usage = "D\[Theta]Ylm[l, m] = \[PartialD]_\[Theta] Y_lm(\[Theta], 0) at \[Theta] = \[Pi]/2.";
lfac::usage = "lfac[l] = (l - 2)!/(l + 2)!.";
\[Gamma]::usage = "\[Gamma][l] = (l + 2)(l - 1)/2.";
\[CapitalLambda]::usage = "\[CapitalLambda][l, r] = \[Gamma][l] + 3/r.";
EGISCO::usage = "EGISCO = 2 Sqrt[2]/3, the specific energy of the ISCO.";
LGISCO::usage = "LGISCO = 2 Sqrt[3], the specific angular momentum of the ISCO.";


(* ===== Root finding ===== *)

FindRootEasyFunction::usage = "FindRootEasyFunction[f, rmin, rmax, tol] finds a root of f in [rmin, rmax] by bisection (defaults 2, 100, 10^-15). Returns $Failed if f has the same sign at both ends.";
FindRootEasyFunction::nobracket = "f has the same sign at `1` and at `2`: bisection cannot start.";


(* ===== Geodesics ===== *)

rpdot::usage = "rpdot[rp, rs, sr] = dr_p/dt along the orbit.";
rpdotres::usage = "rpdotres[rp, rs, sr] = (dr_p/dt)/(rp - 2).";
tp::usage = "tp[rp, rs, sr] gives the coordinate time t at radius rp on the branch sr (t = 0 at the apoapsis of the homoclinic orbit, at r = 3 on the plunge).";
\[Phi]p::usage = "\[Phi]p[rp, rs, sr] gives the azimuth \[Phi] at radius rp on the branch sr (same origin as tp).";
Upp::usage = "Upp[rp, rs] = u^t = dt/d\[Tau] at radius rp, Paper II.";
\[CapitalOmega]p::usage = "\[CapitalOmega]p[rp, rs] = d\[Phi]/dt at radius rp, Paper II; \[CapitalOmega]p[rs, rs] = rs^(-3/2) = \[CapitalOmega]_star.";
\[Phi]0::usage = "\[Phi]0[rs, sr, orbit] gives the phase offset \[Phi]_0 = lim (\[Phi]_p - \[CapitalOmega]_star t) as r -> rs on the branch sr (orbit \"homoclinic\" or \"plunge\"). sr = +1 is the t -> -\[Infinity] end (\[Phi]_0^- of Paper II, Eq. 62), sr = -1 the t -> +\[Infinity] end (\[Phi]_0^+).";
rpofT::usage = "rpofT[t, rs, orbit, tol] inverts tp by bisection and returns r_p(t) (tol defaults to 10^-6). orbit is \"homoclinic\" or \"plunge\".";
rpofTFast::usage = "rpofTFast[t, rs, orbit] does the same as rpofT with FindRoot on the closed form, which is faster but less robust.";


(* ===== Sources ===== *)

Aodd::usage = "Aodd[l, m, rs, rp, sr] gives the source coefficient A^o of the odd-parity (Regge-Wheeler) source, Paper II, which enters the kernel K.";
Bodd::usage = "Bodd[l, m, rs, rp] gives the source coefficient B^o of the odd-parity source.";
Aeven::usage = "Aeven[l, m, rs, rp, sr] gives the source coefficient A^e of the even-parity (Zerilli) source.";
Beven::usage = "Beven[l, m, rs, rp] gives the source coefficient B^e of the even-parity source.";
Aoddres::usage = "Aoddres[l, m, rs, rp, sr] = Aodd/(rp - 2)^2.";
Boddres::usage = "Boddres[l, m, rs, rp] = Bodd/(rp - 2)^3.";
Aevenres::usage = "Aevenres[l, m, rs, rp, sr] = Aeven/(rp - 2)^2.";
Bevenres::usage = "Bevenres[l, m, rs, rp] = Beven/(rp - 2)^3.";


(* ::Chapter:: *)
(*Begin private*)


Begin["`Private`"]


(* ::Section:: *)
(*Useful functions*)


M=1;

g[rp_,rs_]:=Sqrt[4-rs(1-2/rp)]
\[CapitalGamma]s[rs_]:=Sqrt[(rs-3)/(rs(6-rs))];

Ylm=Function[{l,m}, SphericalHarmonicY[l,m,\[Pi]/2,0]];
D\[Theta]Ylm=Function[{l,m}, D[SphericalHarmonicY[l,m,\[Theta],0],\[Theta]]/.{\[Theta]-> \[Pi]/2}];
lfac= Function[{l},(l-2)!/(l+2)!];
\[Gamma][l_]:=((l+2)(l-1))/2
\[CapitalLambda][l_,rG_]:=\[Gamma][l]+(3M)/rG
EGISCO=2 Sqrt[2]/3;
LGISCO=2 Sqrt[3];


FindRootEasyFunction[func_,rmin_:2,rmax_:100,tol_:10^-15]:=Module[{middle,fmin,fmax,fmid},fmin=func[rmin];
fmax=func[rmax];
(* check the bracket *)
If[fmin fmax>0,Message[FindRootEasyFunction::nobracket,rmin,rmax];
Return[$Failed];];
(* stopping criteria *)
If[Abs[fmin]<=tol,Return[rmin]];
If[Abs[fmax]<=tol,Return[rmax]];
If[Abs[rmax-rmin]<=tol,Return[(rmin+rmax)/2]];
middle=(rmin+rmax)/2;
fmid=func[middle];
If[fmin fmid<=0,FindRootEasyFunction[func,rmin,middle,tol],FindRootEasyFunction[func,middle,rmax,tol]]]


(* ::Section:: *)
(*Geodesic trajectories*)


rpdot[rp_,rs_,sr_]:=(sr (rp-rs) (rp-2) g[rp,rs])/((rs-2) rp^2);

rpdotres[rp_,rs_,sr_]:=(sr (rp-rs) g[rp,rs])/((rs-2) rp^2);


tp[rp_,rs_,sr_]:=Module[{t0},
(* rs == 6 (e_star = 0, plunge from the ISCO) has its own closed form *)
If[rs==6,Return[-11 Sqrt[2] \[Pi]+2 Sqrt[2] (21+18 I Sqrt[rp/(-6+rp)]-Sqrt[-((-6+rp) rp)])-4 ArcCoth[Sqrt[2]]+44 Sqrt[2] ArcSin[Sqrt[rp]/Sqrt[6]]+4 ArcTanh[Sqrt[-(1/2)+3/rp]]]];

If[rp>rs, Return[sr(  
sr \[Phi]p[rp,rs,sr]/\[CapitalOmega]p[rs,rs]
+4 ArcCoth[2/g[rp,rs]]
+(2 (rs-2) (8+rs-rs^2))/(rs-4)^(3/2)*ArcTan[g[rp,rs]/Sqrt[rs-4]]
-rp (rs-2)/(rs-4) g[rp,rs]
)],

t0=-((Sqrt[36-3 rs] (-2+rs))/(-4+rs))+4 ArcCoth[2/Sqrt[4-rs/3]]+(2 (-2+rs) (8+rs-rs^2) ArcTan[Sqrt[(4-rs/3)/(-4+rs)]])/(-4+rs)^(3/2);
-t0+(\[Phi]p[rp,rs,sr]/\[CapitalOmega]p[rs,rs]+4 ArcCoth[2/g[rp,rs]]
+(2 (rs-2) (8+rs-rs^2))/(rs-4)^(3/2)*ArcTan[g[rp,rs]/Sqrt[rs-4]]
-rp (rs-2)/(rs-4) g[rp,rs]
)
]
]


\[Phi]p[rp_,rs_,sr_]:=Module[{},

If[rp>rs,Return[-sr Sqrt[rs/(6-rs)] Log[Abs[(Sqrt[6-rs]+g[rp,rs])/(Sqrt[6-rs]-g[rp,rs])]]]];

If[
rs<6,
2 Sqrt[-(rs/(-6+rs))] ArcTanh[Sqrt[3] Sqrt[(-6+rs)/(-12+rs)]]-2 Sqrt[-(rs/(-6+rs))] ArcTanh[Sqrt[((-6+rs) rp)/(rs (-2+rp)-4 rp)]],
2Sqrt[3]-2 Sqrt[3] Sqrt[-(rp/(-6+rp))]]

];


Upp[rp_,rs_]:=(rp(rs-2))/((rp-2)(Sqrt[rs(rs-3)]));

\[CapitalOmega]p[rp_,rs_]:=Module[{},
Return[(rs^(3/2) (-2+rp))/((-2+rs) rp^3) ]
];


\[Phi]0[rs_,sr_,orbit_]:=Module[{},
If[orbit=="plunge",
If[rs==6,Return[-((6+11 \[Pi]-2 Sqrt[2] ArcCoth[Sqrt[2]])/(6 Sqrt[3]))],
Return[1/rs^(3/2) (-4 ArcCoth[2/Sqrt[6-rs]]+4 ArcCoth[2/Sqrt[4-rs/3]]+1/(-4+rs)^(3/2) (-2+rs) (rs Sqrt[-24+10 rs-rs^2]-Sqrt[3] Sqrt[-48+16 rs-rs^2]+2 (-8-rs+rs^2) ArcTan[Sqrt[(6-rs)/(-4+rs)]]-2 (-8-rs+rs^2) ArcTan[Sqrt[(4-rs/3)/(-4+rs)]]))]]
];

If[orbit=="homoclinic",
Return[1/rs^(3/2) sr (-4 ArcCoth[2/Sqrt[6-rs]]+((-2+rs) (\[Sqrt](-((-6+rs) (-4+rs))) rs+2 (-8+(-1+rs) rs) ArcSin[Sqrt[6-rs]/Sqrt[2]]))/(-4+rs)^(3/2))]
]

]


rpofT[t_, rs_, orbit_,tol_:10^(-6)] :=Module[{function,rp,r0,r1,sr},
If[orbit!="plunge" && orbit!="homoclinic",Return[None]];

If[orbit=="homoclinic",
If[t==0,Return[(2 rs)/(-4+rs)]];
If[t>=0,sr=-1,sr=1];
{r0,r1,function}={rs+10^(-15),(2 rs)/(-4+rs)-10^(-15),Function[r,t-tp[r,rs,sr]]}];


If[orbit=="plunge",
If[t==0,Return[3]];
sr=1;
{r0,r1,function}={rs-10^(-15),2+10^(-15),Function[r,t-tp[r,rs,sr]]}];

Return[FindRootEasyFunction[function,r0,r1,tol]]
]


rpofTFast[t_, Rc_, orbit_] :=Module[{function,rG,r0,r1,sr},
If[orbit=="homoclinic",
If[t==0,Return[(2 Rc)/(-4+Rc)]];
If[t>=0,sr=-1,sr=1];
{r0,r1,function}={((2 Rc)/(-4+Rc)+Rc)/2,(2 Rc)/(-4+Rc),-sr((-2+Rc) (Sqrt[rG (-Rc (-2+rG)+4 rG)]/(-4+Rc)+(2 Rc^2 ArcTanh[Sqrt[-Rc (-2+rG)+4 rG]/Sqrt[(6-Rc) rG]])/(Sqrt[6-Rc] (-2+Rc))+(2 (-8-Rc+Rc^2) ArcTan[Sqrt[(-Rc (-2+rG)+4 rG)/((-4+Rc) rG)]])/(-4+Rc)^(3/2)-(4 ArcTanh[1/2 Sqrt[4+Rc (-1+2/rG)]])/(-2+Rc)))}];
If[orbit=="plunge"&&Rc<6,{r0,r1,function}={3,2,(-2+Rc)/Sqrt[-4+Rc] (Sqrt[3] Sqrt[(12-Rc)/(-4+Rc)]+(2 (8+Rc-Rc^2) ArcSin[Sqrt[3/2-6/Rc]])/(-4+Rc)-(Sqrt[-((-4+Rc) (Rc (-2+rG)-4 rG) rG)]+2 (8+Rc-Rc^2) ArcSin[Sqrt[((-4+Rc) rG)/Rc]/Sqrt[2]])/(-4+Rc)+(2 Sqrt[-4+Rc] (-2 ArcCoth[2/Sqrt[4-Rc/3]]+(Rc^2 ArcTanh[Sqrt[3+18/(-12+Rc)]])/Sqrt[6-Rc]))/(-2+Rc)-(2 Sqrt[-4+Rc] (-2 ArcCoth[2/Sqrt[4+Rc (-1+2/rG)]]+(Rc^2 ArcTanh[Sqrt[((-6+Rc) rG)/(Rc (-2+rG)-4 rG)]])/Sqrt[6-Rc]))/(-2+Rc))}];
If[orbit=="plunge"&&Rc==6,{r0,r1,function}={3,2,-11 Sqrt[2] \[Pi]+2 Sqrt[2] (21+18 I Sqrt[rG/(-6+rG)]-Sqrt[-((-6+rG) rG)])-4 ArcCoth[Sqrt[2]]+44 Sqrt[2] ArcSin[Sqrt[rG]/Sqrt[6]]+4 ArcTanh[Sqrt[-(1/2)+3/rG]]}];

If[orbit!="plunge" && orbit!="homoclinic",Return[None]];

Return[Re[rG /.FindRoot[function==t,{rG,r0}]]]

]


(* ::Section:: *)
(*Sources*)


(* ::Text:: *)
(*Rescaled sources: Ares = A/(rp - 2)^2, Bres = B/(rp - 2)^3.*)


Boddres[l_,m_,rs_,rp_]:=(16 \[Pi] rs^2 (rs^2+(-3+rs) rp^2) D\[Theta]Ylm[l,m])/(l (1+l) Sqrt[-3+rs] (-2+rs)^2 rp^6 \[Gamma][l]);

Bevenres[l_,m_,rs_,rp_]:=(8 \[Pi] rs (rs^2+(-3+rs) rp^2) Ylm[l,m])/((-2+rs) Sqrt[(-3+rs) rs] rp^4 (1+\[Gamma][l]) (3+rp \[Gamma][l]));


Aoddres[l_,m_,rs_,rp_,sr_]:=(16 \[Pi] rs (-8 rp^3+5 rs rp^2 (3+rp)-rs^2 rp^2 (5+rp)+rs^3 (-7+2 rp)) D\[Theta]Ylm[l,m])/(l (1+l) Sqrt[-3+rs] (-2+rs)^2 rp^7 \[Gamma][l])+I (sr) (16 m \[Pi] rs^(5/2) (rs-rp) Sqrt[(rp (-rs (-2+rp)+4 rp))/(-3+rs)] D\[Theta]Ylm[l,m])/(l (1+l) (-2+rs)^2 rp^7 \[Gamma][l]);
Aevenres[l_,m_,rs_,rp_,sr_]:=1/((-2+rs) rp^5) 8 \[Pi] Sqrt[(-3+rs) rs] Ylm[l,m] (-((2 (l+l^2-2 m^2) rs^2 Gamma[-1+l])/((-3+rs) Gamma[3+l]))-((3 (rs^2 rp^2-8 rp^3+rs^3 (3+rp)+rs rp^2 (-3+2 rp)))/((-3+rs) rs)+rp \[Gamma][l] ((8 rs^2)/(-3+rs)+rp^2 (6+rp)+((rs^2 rp)/(-3+rs)+rp^3) \[Gamma][l]))/((1+\[Gamma][l]) (3+rp \[Gamma][l])^2))+I (sr) (32 m \[Pi] rs (rs-rp) Sqrt[(-rs (-2+rp)+4 rp)/(-3+rs)] Ylm[l,m])/(l (1+l) (-2+rs) rp^(9/2) (3+rp \[Gamma][l]));


Bodd[l_,m_,rs_,rp_]:=(16 \[Pi] (-2+rp)^3 rs^2 (rp^2 (-3+rs)+rs^2) D\[Theta]Ylm[l,m])/(l (1+l) rp^6 Sqrt[-3+rs] (-2+rs)^2 \[Gamma][l]);
Beven[l_,m_,rs_,rp_]:=(8 \[Pi] (-2+rp)^3 rs (rp^2 (-3+rs)+rs^2) Ylm[l,m])/(rp^4 (-2+rs) Sqrt[(-3+rs) rs] (1+\[Gamma][l]) (3+rp \[Gamma][l]));
Aodd[l_,m_,rs_,rp_,sr_]:=(16 \[Pi] (-2+rp)^2 rs ((-8 rp^3+5 rp^2 (3+rp) rs-rp^2 (5+rp) rs^2+(-7+2 rp) rs^3)/Sqrt[-3+rs]+I m Sqrt[-((rp (rp (-4+rs)-2 rs))/(-3+rs))] rs^(3/2) (-rp+rs) sr) D\[Theta]Ylm[l,m])/(l (1+l) rp^7 (-2+rs)^2 \[Gamma][l]);
Aeven[l_,m_,rs_,rp_,sr_]:=1/(rp^5 (-2+rs)) 8 \[Pi] (-2+rp)^2 Ylm[l,m] ((4 I m Sqrt[rp] rs (-rp+rs) Sqrt[(-rp (-4+rs)+2 rs)/(-3+rs)] sr)/(l (1+l) (3+rp \[Gamma][l]))+Sqrt[(-3+rs) rs] (-((2 (l+l^2-2 m^2) rs^2 Gamma[-1+l])/((-3+rs) Gamma[3+l]))-((3 (2 rp^3 (-4+rs)+rp^2 (-3+rs) rs+3 rs^3+rp rs^3))/((-3+rs) rs)+rp \[Gamma][l] (rp^2 (6+rp)+(8 rs^2)/(-3+rs)+(rp^3+(rp rs^2)/(-3+rs)) \[Gamma][l]))/((1+\[Gamma][l]) (3+rp \[Gamma][l])^2)));


(* ::Chapter:: *)
(*End package*)


End[]
EndPackage[]
