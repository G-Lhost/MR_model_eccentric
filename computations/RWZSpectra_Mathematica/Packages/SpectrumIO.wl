(* ::Package:: *)

(* :Title: SpectrumIO *)
(* :Context: SpectrumIO` *)
(* :Summary:
     Reading and writing of the spectrum files. One file holds, for one l and one eccentricity,
     the rows  e, l, m, omega, ReC, ImC  for m = l, ..., 1, where C(omega) = i alpha(omega)/(omega - m Omega_star).
     omega, ReC and ImC are written in InputForm (exact omega, full precision for C).
     File names: Modes<In|Up><l>e0<Round[10^5 e]><Homo|Critical>.csv, e.g. ModesIn2e010000Homo.csv
     for the homoclinic orbit, l = 2, e = 1/10. The writers are those of the production scripts.
*)

BeginPackage["SpectrumIO`"];

SpectrumFileName::usage =
  "SpectrumFileName[orbit, radiation, l, e] gives the base name (without .csv) of a spectrum file, \
e.g. \"ModesIn2e010000Homo\" for orbit = \"homoclinic\", radiation = \"In\", l = 2, e = 1/10 \
(suffix \"Critical\" for orbit = \"plunge\").";

AppendFourierModesChunkCSV::usage =
  "AppendFourierModesChunkCSV[base, e, l, m, omegas, Cs] appends the rows e, l, m, omega, Re C, Im C to base.csv, \
writing the header first if the file does not exist or is empty.";

MergeCSVFiles::usage =
  "MergeCSVFiles[final, {base1, base2, ...}] writes final.csv with one header followed by the rows of \
base1.csv, base2.csv, ... (missing files are skipped).";

ReadSpectrumCSV::usage =
  "ReadSpectrumCSV[file] reads a spectrum file and returns an Association {l, m} -> {{omega, C}, ...}, \
with omega exact and C = ReC + I ImC.";

Begin["`Private`"];

SpectrumFileName[orbit_String, radiation_String, l_Integer, e_] :=
  StringJoin["Modes", radiation, ToString[l], "e0", ToString[Round[10^5*e]],
   Switch[orbit, "homoclinic", "Homo", "plunge", "Critical"]];

(* --- Append one "chunk" of FourierModes to a CSV file --- *)
(* --- Writes the header row only if the file does not exist yet (or is empty) --- *)
AppendFourierModesChunkCSV[filename_, e_, l_, m_, omegaChunk_, valChunk_] := Module[
  {FILENAME = StringJoin[filename, ".csv"], io, isNew},
  isNew = !FileExistsQ[FILENAME] || FileByteCount[FILENAME] == 0;
  io = OpenAppend[FILENAME];
  If[isNew,
    WriteString[io, StringRiffle[{"e", "l", "m", "omega", "ReC", "ImC"}, ","], "\n"]
  ];
  Do[
    WriteString[io,
      StringRiffle[
        {ToString[N[e], InputForm], ToString[l], ToString[m],
          ToString[omegaChunk[[k]], InputForm],
          ToString[Re[valChunk[[k]]], InputForm],
          ToString[Im[valChunk[[k]]], InputForm]},
        ","
      ],
      "\n"
    ],
    {k, Length[omegaChunk]}
  ];
  Close[io];
  Return[]
]

MergeCSVFiles[finalFilename_, tempFilenames_List] := Module[{header, allRows, data},
  header = {"e", "l", "m", "omega", "ReC", "ImC"};
  allRows = Join @@ Table[
    If[FileExistsQ[f <> ".csv"],
      data = Import[f <> ".csv", "CSV"];
      Rest[data], (* strip the header row from each temporary file *)
      {}
    ],
    {f, tempFilenames}
  ];
  Export[finalFilename <> ".csv", Prepend[allRows, header], "CSV"];
]

toNumber[x_String] := ToExpression[x];
toNumber[x_] := x;

ReadSpectrumCSV[file_String] := Module[{rows},
  rows = Rest[Import[file, "CSV"]];
  rows = Map[toNumber, rows, {2}];
  GroupBy[rows, ({#[[2]], #[[3]]} &) -> ({#[[4]], #[[5]] + I #[[6]]} &)]];

End[];

EndPackage[];
