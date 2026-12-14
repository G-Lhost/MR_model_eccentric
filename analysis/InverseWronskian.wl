(* ::Package:: *)

(* :Title: InverseWronskian *)
(* :Context: InverseWronskian` *)
(* :Summary:
     Inverse Wronskian 1/W = 1/(2 i omega A^inc_l(omega)), the same for the
     Regge-Wheeler and Zerilli equations.
     With a table OneOver2iwAinData<l>.csv in $InverseWronskianDirectory (columns "omega",
     "Re(1/(2IwAin_<l>))", "Im(1/(2IwAin_<l>))"; omega in [-6, 6] with step 1/2000, values stored with
     their precision), 1/W is interpolated in omega from the table.
     Without a table, 1/W is computed at each frequency from the homogeneous Regge-Wheeler solutions of
     HSCSolverHomogeneousRWZ.wl (same folder), R_In ~ e^(-i omega x) at the horizon and
     R_Up ~ e^(i omega x) at infinity (x the tortoise coordinate):
       W = f(r) [R_In(r) R_Up'(r) - R_Up(r) R_In'(r)],   f = 1 - 2/r,   evaluated at r = 3.
*)

BeginPackage["InverseWronskian`"];

OneOver2iwAinDataFunction::usage =
  "OneOver2iwAinDataFunction[l] returns 1/(2 i omega A^inc_l(omega)) as a function of omega: the interpolated \
table OneOver2iwAinData<l>.csv if it is in $InverseWronskianDirectory, otherwise InverseWronskianFromSolutions[l, #] &. \
The result is kept in memory.";

InverseWronskianFromSolutions::usage =
  "InverseWronskianFromSolutions[l, omega] computes 1/(2 i omega A^inc_l(omega)) from the homogeneous Regge-Wheeler \
solutions In and Up, with 30 digits (give omega as an exact number). InverseWronskianFromSolutions[l, omega, prec] uses \
prec digits. It gives 0 at omega = 0 and keeps its values in memory.";

$InverseWronskianDirectory::usage =
  "$InverseWronskianDirectory is the folder that holds the tables OneOver2iwAinData<l>.csv \
(default: the first folder that holds tables among InverseWronskian next to this file, \
../computations/RWZSpectra_Mathematica/Data/InverseWronskian and ../RWZSpectra_Mathematica/Data/InverseWronskian).";

ClearInverseWronskianCache::usage =
  "ClearInverseWronskianCache[] removes the tables and the values of 1/W kept in memory.";

OneOver2iwAinDataFunction::solutions =
  "Table OneOver2iwAinData`1`.csv not found in `2`: 1/W is computed from the homogeneous solutions at each frequency.";
OneOver2iwAinDataFunction::badcols =
  "File `1` does not contain the columns omega, Re(1/(2IwAin_`2`)) and Im(1/(2IwAin_`2`)).";

Begin["`Private`"];

$here = If[StringQ[$InputFileName] && $InputFileName =!= "", DirectoryName[$InputFileName], Directory[]];

(* The first of these folders that holds tables: InverseWronskian next to this file, then the folder
   Data/InverseWronskian of RWZSpectra_Mathematica (../computations/RWZSpectra_Mathematica in the code
   repository, or ../RWZSpectra_Mathematica). If none holds tables, InverseWronskian next to this file. *)
$InverseWronskianDirectory = With[{dirs = {
     FileNameJoin[{$here, "InverseWronskian"}],
     FileNameJoin[{ParentDirectory[$here], "computations", "RWZSpectra_Mathematica", "Data", "InverseWronskian"}],
     FileNameJoin[{ParentDirectory[$here], "RWZSpectra_Mathematica", "Data", "InverseWronskian"}]}},
   SelectFirst[dirs, FileNames["OneOver2iwAinData*.csv", #] =!= {} &, First[dirs]]];


(* ::Section:: *)
(*Tables*)


tableFile[l_Integer] :=
  With[{file = FileNameJoin[{$InverseWronskianDirectory, "OneOver2iwAinData" <> ToString[l] <> ".csv"}]},
   If[StringQ[$InverseWronskianDirectory] && FileExistsQ[file], file, Missing["NotFound"]]];

(* The strings of the table are converted with ToExpression, so that the stored precision is kept,
   and the complex values are interpolated in omega. *)
readTable[file_String, l_Integer] := Module[{raw, header, rows, re, im},
   raw = Import[file, "CSV"];
   header = First[raw];
   re = "Re(1/(2IwAin_" <> ToString[l] <> "))";
   im = "Im(1/(2IwAin_" <> ToString[l] <> "))";
   If[! SubsetQ[header, {"omega", re, im}], Message[OneOver2iwAinDataFunction::badcols, file, l]; Return[$Failed]];
   rows = AssociationThread[header -> #] & /@ ToExpression[Rest[raw]];
   Interpolation[Transpose[{rows[[All, "omega"]], rows[[All, re]] + I rows[[All, im]]}]]];


(* ::Section:: *)
(*Wronskian of the homogeneous solutions*)


solutionValues = <||>;

wronskianFromSolutions[l_, omega_, prec_] := Module[{w = N[omega, prec + 5], r = N[3, prec + 5], in, up},
   If[! MemberQ[$Packages, "HSCSolverHomogeneousRWZ`"], Get[FileNameJoin[{$here, "HSCSolverHomogeneousRWZ.wl"}]]];
   in = HSCSolverHomogeneousRWZ`RWsolverIn[l, w, r];
   up = HSCSolverHomogeneousRWZ`RWsolverUp[l, w, r];
   (1 - 2/r) (in[[1]][r] up[[2]][r] - up[[1]][r] in[[2]][r])];

InverseWronskianFromSolutions[l_Integer, omega_?NumericQ, prec_Integer : 30] :=
  Which[
   omega == 0, 0,
   KeyExistsQ[solutionValues, {l, omega, prec}], solutionValues[{l, omega, prec}],
   True, solutionValues[{l, omega, prec}] = 1/wronskianFromSolutions[l, omega, prec]];


(* ::Section:: *)
(*Inverse Wronskian of one l*)


cache = <||>;

OneOver2iwAinDataFunction[l_Integer] := Module[{file, f},
   If[KeyExistsQ[cache, l], Return[cache[l]]];
   file = tableFile[l];
   f = If[MissingQ[file],
     Message[OneOver2iwAinDataFunction::solutions, l, $InverseWronskianDirectory];
     With[{ll = l}, InverseWronskianFromSolutions[ll, #] &],
     readTable[file, l]];
   If[f =!= $Failed, cache[l] = f];
   f];

ClearInverseWronskianCache[] := (cache = <||>; solutionValues = <||>;);

End[];

EndPackage[];
