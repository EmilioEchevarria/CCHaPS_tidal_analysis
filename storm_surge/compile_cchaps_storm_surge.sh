module load intel-cc/2020.4.304
module load intel-mkl/2020.1.217
module load intel-fc/2020.4.304
module load netcdf/4.8.0-intel20
module load openmpi/4.1.4-ofed54-intel20

export NC_INC="-I/apps/netcdf/4.8.0-intel20/include/"
export NC_LIB="-L/apps/netcdf/4.8.0-intel20/lib64/ -lnetcdff -lnetcdf"
export LD_LIBRARY_PATH=$LD_LIBRARY_PATH:/apps/netcdf/4.8.0-intel20/lib64

rm -f *.o

mpifort -O3 -xHost -qopenmp cchaps_surge_stats.F90 $NC_INC $NC_LIB -mkl=parallel -o cchaps_surge_stats