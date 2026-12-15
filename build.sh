#!/bin/bash

set -e

cleanup() {
    echo "Cleaning up intermediate files..."
    rm -rf build
    rm -f "$EXECUTABLE" *.o *.mod
    echo "Cleanup complete."
}

# -----------------------------------------------------------------------------
user_defined_builddir=false
openmp_compile=false
compute_mode="serial"
clean=false
debug=false
# Loop through the arguments
while [[ "$#" -gt 0 ]]; do
  case "$1" in
    -b|--builddir)
      BIN_PATH="$2"
      user_defined_builddir=true
      shift 2
      ;;
    -o|--openmp)
      openmp_compile=true
      compute_mode="cpu"
      shift
      ;;
    --compute)
      compute_mode="$2"
      case "$compute_mode" in
        serial|cpu|gpu|hybrid)
          ;;
        *)
          echo "Invalid compute mode: $compute_mode"
          echo "Usage: cmd [-b install_directory] [-c|--clean] [-d|--debug] [-o|--openmp] [--compute serial|cpu|gpu|hybrid]"
          exit 1
          ;;
      esac
      if [[ "$compute_mode" == "cpu" || "$compute_mode" == "gpu" || "$compute_mode" == "hybrid" ]]; then
        openmp_compile=true
      fi
      shift 2
      ;;
    --gpu)
      openmp_compile=true
      compute_mode="gpu"
      shift
      ;;
    -c|--clean)
      clean=true
      shift
      ;;
    -d|--debug)
      debug=true
      shift
      ;;
    -*|--*)
      echo "Unknown option: $1"
      echo "Usage: cmd [-b install_directory] [-c|--clean] [-d|--debug] [-o|--openmp] [--compute serial|cpu|gpu|hybrid]"
      exit 1
      ;;
    *)
      echo "Unexpected argument: $1"
      exit 1
      ;;
  esac
done
# -----------------------------------------------------------------------------

# Detect OS
UNAME_S=$(uname -s)
arch=$(uname -m | tr '[:upper:]' '[:lower:]')
os=$(uname -s | tr '[:upper:]' '[:lower:]')

INCLUDE_PATH="$CONDA_PREFIX/include"
LIB_PATH=`echo $CONDA_PREFIX/lib` 

echo "Include path is set to $INCLUDE_PATH"
echo "Library path is set to $LIB_PATH"
# export LD_LIBRARY_PATH=/usr/local/jsonfortran-gnu-9.0.2/lib:$LD_LIBRARY_PATH

echo "Listed files and directories in the include path"
echo "Listed files and directories in the library path"

if [[ "$user_defined_builddir" = false ]]; then
    # BIN_PATH=`echo $BASE_PATH/envs/seidart/bin`
    BIN_PATH=`echo $CONDA_PREFIX/bin`
fi

echo "Install path is set to $BIN_PATH"

# Check if the OS is macOS
if [[ "$(uname)" == "Darwin" ]]; then
    # Ensure that CONDA_PREFIX is set (it should be if your environment is activated)
    if [ -n "$CONDA_PREFIX" ]; then
        export DYLD_LIBRARY_PATH="$CONDA_PREFIX/lib:$DYLD_LIBRARY_PATH"
        echo "DYLD_LIBRARY_PATH set to: $DYLD_LIBRARY_PATH"
    else
        echo "Warning: CONDA_PREFIX is not set. Are you sure the conda environment is activated?"
    fi
fi

# !!!! Test
# Detect OS and ensure correct linking
if [[ "$OSTYPE" == "darwin"* ]]; then
    # macOS: explicitly link iconv
    ICONV="-liconv"
else
    # Linux: no need to explicitly link iconv
    ICONV=""
fi

# -----------------------------------------------------------------------------
# Compiler and flags
FC=$(which gfortran)
echo "Using GFortran from $FC"

# Debugging options are the first FFLAGS. Uncomment when necessary
# FFLAGS=" -I${INCLUDE_PATH} -L${LIB_PATH} -ljsonfortran -march=native -funroll-loops -g -Wall -fbacktrace -ffpe-trap=invalid,zero,overflow -fcheck=all -fPIC -O2 -ffast-math -ffp-contract=fast"
# These are the production flags
# if [[ "$debug" = true ]]; then 
#   FFLAGS="-I${INCLUDE_PATH} -L${LIB_PATH} -ljsonfortran -std=f2008 -g -Og \
#                                           -fbacktrace -fcheck=all \
#                                           -ffpe-trap=invalid,zero,overflow \
#                                           -finit-real=snan -finit-integer=0 \
#                                           -Wall"
# else
LIBFLAGS="-ljsonfortran -llapack -lblas -lzstd -lfftw3"
FFLAGS="-cpp -I${INCLUDE_PATH} -L${LIB_PATH} -O3 -march=native -funroll-loops -ffast-math -ffp-contract=fast -fomit-frame-pointer -fPIC -Wall"
# fi 

# OpenMP support (optional)
LINK_FLAGS=""
if [[ "$openmp_compile" = true ]]; then
    FFLAGS="$FFLAGS -fopenmp"
    LINK_FLAGS="-fopenmp"
fi

case "$compute_mode" in
  cpu)
    FFLAGS="$FFLAGS -DSEIDART_OPENMP_CPU"
    ;;
  gpu)
    FFLAGS="$FFLAGS -DSEIDART_OPENMP_GPU"
    ;;
  hybrid)
    FFLAGS="$FFLAGS -DSEIDART_OPENMP_CPU -DSEIDART_OPENMP_GPU"
    ;;
esac

if [[ "$compute_mode" == "gpu" || "$compute_mode" == "hybrid" ]]; then
    if [[ -n "$OFFLOAD_TARGET" ]]; then
        FFLAGS="$FFLAGS -foffload=$OFFLOAD_TARGET"
        echo "OpenMP offload target is set to $OFFLOAD_TARGET"
    else
        echo "OpenMP GPU offload requested. Set OFFLOAD_TARGET, e.g. nvptx-none or amdgcn-amdhsa, if your compiler needs an explicit target."
    fi
fi

echo "Compute mode is set to $compute_mode"

# Source files
SRC_DIR="src/fortran"
SOURCES="$SRC_DIR/constants.f08 \
         $SRC_DIR/seidart_types.f08 \
         $SRC_DIR/seidartio.f08 \
         $SRC_DIR/averaging.f08 \
         $SRC_DIR/plane_wave_source.f08 \
         $SRC_DIR/tensor_operations.f08 \
         $SRC_DIR/cpmlfdtd.f08 \
         $SRC_DIR/pseudospectral_stencils.f08 \
         $SRC_DIR/absorbing_boundary.f08 \
         $SRC_DIR/pseudospectralfdtd.f08 \
         $SRC_DIR/source.f08 \
         $SRC_DIR/imex.f08 \
         $SRC_DIR/main.f08"
EXECUTABLE="seidartfdtd-$os-$arch"

# Create executable directory if it doesn't exist
mkdir -p "$BIN_PATH"

# Compile the executable
echo "Compiling the SeidarT CPML FDTD executable..."
# $FC -v $FFLAGS $ICONV -o $EXECUTABLE $SOURCES 

# -------
mkdir -p build
# Define the base flags (removed -cpp if you wish, but needed for #ifdefs)
BASE_FLAGS="$FFLAGS $ICONV -Jbuild"

echo "Step 1: Compiling Base Modules..."
$FC $BASE_FLAGS -c src/fortran/constants.f08 -o build/constants.o
$FC $BASE_FLAGS -c src/fortran/seidart_types.f08 -o build/seidart_types.o

echo "Step 2: Compiling IO and Utilities..."
$FC $BASE_FLAGS -c src/fortran/seidartio.f08 -o build/seidartio.o
$FC $BASE_FLAGS -c src/fortran/averaging.f08 -o build/averaging.o
$FC $BASE_FLAGS -c src/fortran/tensor_operations.f08 -o build/tensor_operations.o

echo "Step 3: Compiling Solver and Physics..."
$FC $BASE_FLAGS -c src/fortran/plane_wave_source.f08 -o build/plane_wave_source.o
$FC $BASE_FLAGS -c src/fortran/cpmlfdtd.f08 -o build/cpmlfdtd.o
$FC $BASE_FLAGS -c src/fortran/pseudospectral_stencils.f08 -o build/pseudospectral_stencils.o
$FC $BASE_FLAGS -c src/fortran/absorbing_boundary.f08 -o build/absorbing_boundary.o
$FC $BASE_FLAGS -c src/fortran/source.f08 -o build/source.o
$FC $BASE_FLAGS -c src/fortran/spectral_operators.f08 -o build/spectral_operators.o
$FC $BASE_FLAGS -c src/fortran/pseudospectralfdtd.f08 -o build/pseudospectralfdtd.o
$FC $BASE_FLAGS -c src/fortran/imex.f08 -o build/imex.o
$FC $BASE_FLAGS -c src/fortran/main.f08 -o build/main.o

echo "Step 4: Linking everything..."
$FC build/*.o -L"$LIB_PATH" $LIBFLAGS $ICONV \
    -o "$EXECUTABLE" > compile_output.txt 2>&1
# $FC build/*.o -o "$EXECUTABLE" \
#     $FFLAGS -L"$LIB_PATH" $LIBFLAGS > compile_output.txt 2>&1

# ------

if ! $FC build/*.o $LINK_FLAGS -L"$LIB_PATH" $LIBFLAGS $ICONV \
        -o "$EXECUTABLE" > compile_output.txt 2>&1; then
    echo "Linking failed. Check compile_output.txt for details."
    cat compile_output.txt
    exit 1
fi

# If debug mode, exit after successful build
if [[ "$debug" = true ]]; then
    echo "Debug build complete; skipping installation."
    [[ "$clean" = true ]] && cleanup
    exit 0
fi

# -----------------------------------------------------------------------------
# Move the executable to the correct folder
echo "Moving the executable to $BIN_PATH..."
mv "$EXECUTABLE" "$BIN_PATH/seidartfdtd" || exit 1

echo "Build and installation complete. Executable is located in $BIN_PATH."
if [[ "$clean" = true ]]; then
    cleanup
fi

