################
# Fortran Flags
################
set(CMAKE_Fortran_COMPILER "/sw-eb/software/impi/2021.9.0-intel-compilers-2023.1.0/mpi/2021.9.0/bin/mpiifort" CACHE STRING "" FORCE)
set(CMAKE_Fortran_FLAGS "-O3 -ip -fp-model precise -I/sw-eb/software/ELPA/2023.05.001-intel-2023a/include/elpa-2023.05.001/modules" CACHE STRING "" FORCE)
set(Fortran_MIN_FLAGS "-O0 -fp-model precise" CACHE STRING "" FORCE)
set(CMAKE_Fortran_INCLUDE_PATH "/sw-eb/software/ELPA/2023.05.001-intel-2023a/include/elpa-2023.05.001/modules" CACHE PATH "" FORCE)

################
# C and C++ Flags
################
set(CMAKE_C_COMPILER   "/sw-eb/software/impi/2021.9.0-intel-compilers-2023.1.0/mpi/2021.9.0/bin/mpiicc"  CACHE STRING "" FORCE)
set(CMAKE_C_FLAGS "-O3 -ip -fp-model precise -std=gnu99 -qopenmp" CACHE STRING "" FORCE)
set(CMAKE_CXX_COMPILER "/sw-eb/software/impi/2021.9.0-intel-compilers-2023.1.0/mpi/2021.9.0/bin/mpiicpc" CACHE STRING "" FORCE)
set(CMAKE_CXX_FLAGS "-O3 -ip -fp-model precise -qopenmp" CACHE STRING "" FORCE)

################
# Libraries
################
set(LIB_PATHS "/sw-eb/software/imkl/2023.1.0/mkl/2023.1.0/lib/intel64" CACHE STRING "" FORCE)
set(LIBS "mkl_intel_lp64 mkl_sequential mkl_core mkl_blacs_intelmpi_lp64 mkl_scalapack_lp64" CACHE STRING "" FORCE)

################
# ELPA
################
set(USE_ELPA ON CACHE BOOL "" FORCE)
set(USE_EXTERNAL_ELPA ON CACHE BOOL "" FORCE)
set(ELPA_DIR "/sw-eb/software/ELPA/2023.05.001-intel-2023a" CACHE PATH "" FORCE)
set(ELPA_LIBRARY_DIR "${ELPA_DIR}/lib" CACHE PATH "" FORCE)
set(ELPA_INCLUDE_DIR "${ELPA_DIR}/include/elpa-2023.05.001/modules" CACHE PATH "" FORCE)
set(ELPA_LIBRARIES "${ELPA_LIBRARY_DIR}/libelpa_openmp.so" CACHE STRING "" FORCE)
set(ELPA_USE_OPENMP ON CACHE BOOL "" FORCE)

# Linker flags (note: no quotes around libraries)
set(CMAKE_EXE_LINKER_FLAGS "-L${ELPA_LIBRARY_DIR} -lelpa_openmp" CACHE STRING "" FORCE)

################
# Optional Flags
################
set(USE_MPI ON CACHE BOOL "" FORCE)
set(USE_SCALAPACK ON CACHE BOOL "" FORCE)
set(USE_HDF5 OFF CACHE BOOL "" FORCE)