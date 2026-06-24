Calculate tidal amplitudes and storm surge statistics from CCHaPS projections

There's a script to compile the program (compile_cchaps_tidal_analysis.sh), for now used in petrichor only.

To run it, you'll need to load these libraries:

```
module load intel-cc/2020.4.304
module load intel-mkl/2020.1.217
module load intel-fc/2020.4.304
module load netcdf/4.8.0-intel20
```

The code can take a single file, multiple files (defined with *, {}, ??, etc) or a text file with the names of the input files in each line. 

Example:

Just one year:

`./cchaps_tidal_analysis /path/to/CCHaPS/hindcast/national-mesh/1hr/zos/zos_cchaps_hindcast_BARRA-R2_WHACS_ERA5_1hr_202001010000-202012312300.nc tidal_magnitudes_2020.nc`


20-year time slice (coinciding with the historical period of the projections runs):
`./cchaps_tidal_analysis /path/to/CCHaPS/hindcast/national-mesh/1hr/zos/zos_cchaps_hindcast_BARRA-R2_WHACS_ERA5_1hr_{1995..2014}.nc tidal_magnitudes_CCHaPS.nc`


Tidal constituents included:

M2
S2
N2
K2
K1
O1
P1
Q1
M4
MS4
MN4