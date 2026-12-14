# Inverse Wronskian tables

This folder holds the files `OneOver2iwAinData<l>.csv` (one per l), which tabulate 1/(2iωA^inc_l(ω)) for
ω ∈ [−6, 6] with step 1/2000. Columns: `"omega"`, `"Re(1/(2IwAin_<l>))"`, `"Im(1/(2IwAin_<l>))"`;
the values are stored with their precision and read with `ToExpression`.

The table for l = 2 is included. The tables for l = 2, ..., 8 are in `InverseWronskian.zip` on Zenodo
(https://zenodo.org/records/25118261). From the folder `RWZSpectra_Mathematica`:

```bash
unzip -n InverseWronskian.zip -d Data -x '__MACOSX/*'
```

`InverseWronskian.wl` reads the tables from this folder. To use another folder:

```wolfram
$InverseWronskianDirectory = "/path/to/the/tables";
```

Without a table for l, 1/W is computed at each frequency from the homogeneous Regge-Wheeler solutions
(about one second per frequency). At the tabulated frequencies the values agree with the tables to about
24 significant digits; between them, the interpolated table is accurate to about 10⁻¹¹.
