#!/bin/bash
# Installs boltzmannFoam for one user: ./install.sh [--compile] [--prefix folder] [--no-apt]
#
# Use matching Ubuntu 24.04 binaries or compile the library and all three commands together.
set -e
export BOLTZMANN_PRECISION=${BOLTZMANN_PRECISION:-DP}
HERE="$(cd "$(dirname "$0")" && pwd)"
PREFIX="$HOME/.local/share/boltzmannFoam"; BIN="$HOME/.local/bin"; COMPILE=no; APT=yes
while [ $# -gt 0 ]
do
    case "$1" in
        --compile) COMPILE=yes;;
        --prefix) PREFIX="$2"; BIN="$2/bin-links"; shift;;
        --no-apt) APT=no;;
        *) sed -n '2,7p' "$0"; exit 1;;
    esac
    shift
done
[ -n "$PREFIX" ] && [ "$PREFIX" != / ] || exit 1
mkdir -p "$PREFIX"; PREFIX="$(cd "$PREFIX" && pwd)"; LOG="$PREFIX/install.log"
say() { echo; echo "== $*"; }

SUDO=""; [ "$(id -u)" = 0 ] || SUDO=sudo
need() { dpkg -s "$1" > /dev/null 2>&1; }

say "OpenFOAM and Python"
command -v dpkg > /dev/null || { echo "This script is for Ubuntu and Debian. On Windows use WSL, on a Mac use Docker: see LAPTOP.md."; exit 1; }
LIST="openfoam openmpi-bin libfftw3-single3 libfftw3-double3 python3 python3-numpy python3-matplotlib"
MISS=""; for p in $LIST; do need $p || MISS="$MISS $p"; done
if [ -n "$MISS" ] && [ "$APT" = yes ]
then
    echo "to install:$MISS"
    $SUDO true
    $SUDO apt-get update > "$LOG" 2>&1 || true
    if ! need openfoam && [ -z "$(apt-cache policy openfoam 2> /dev/null | sed -n 's/ *Candidate: *//p' | grep -v none)" ]
    then
        tail -n 3 "$LOG"
        echo "$(. /etc/os-release; echo "$PRETTY_NAME") offers no package openfoam. Ubuntu 22.04 and 24.04 have it."
        echo "On every other system take the way over Docker in LAPTOP.md, which brings its own Ubuntu 24.04."
        exit 1
    fi
    $SUDO env DEBIAN_FRONTEND=noninteractive apt-get install -y --no-install-recommends $MISS >> "$LOG" 2>&1 \
        || { tail -n 12 "$LOG"; echo "the installation of the packages failed; the whole output is in $LOG"; exit 1; }
fi
command -v snappyHexMesh > /dev/null || { echo "OpenFOAM is missing: sudo apt install openfoam"; exit 1; }
V=$(dpkg-query -W -f '${Version}' openfoam 2> /dev/null | cut -d. -f1)
echo "OpenFOAM v$V"
[ "$V" = 1912 ] || echo "warning: this installer targets the v1912 distribution package"

mkdir -p "$PREFIX/bin" "$PREFIX/lib" "$BIN"
ready() { WM_PROJECT_DIR=/usr/share/openfoam LD_LIBRARY_PATH="$PREFIX/lib" "$PREFIX/bin/boltzmannFoam" -help > /dev/null 2>&1; }

say "boltzmannFoam"

if [ "$COMPILE" = no ]; then
    COMPILE=yes
    os=$(. /etc/os-release; echo "$ID-$VERSION_ID")
    if [ "$os" = ubuntu-24.04 ] && [ "$V" = 1912 ] && [ "$BOLTZMANN_PRECISION" = DP ]; then
        case "$(uname -m)" in
            x86_64)
                types=x86_64-generic
                if grep -qw avx2 /proc/cpuinfo && grep -qw fma /proc/cpuinfo; then
                    types="x86_64-avx2 $types"
                fi ;;
            aarch64) types=aarch64 ;;
            *) types= ;;
        esac
        for kind in $types; do
            package="$HERE/programs/ubuntu24.04-$kind"
            [ -f "$package/SHA256SUMS" ] || continue
            # Old archives have no version marker and implement the 0.12.1 solver.
            [ -f "$package/VERSION" ] && grep -Fxq '0.15.1' "$package/VERSION" || continue
            grep -Eq '  VERSION$' "$package/SHA256SUMS" || continue
            (cd "$package" && sha256sum -c SHA256SUMS) || { echo "Binary checksum failed. Try --compile from a clean checkout."; exit 1; }
            install -m 755 "$package/bin/"{boltzmannFoam,boltzmannInitialise,boltzmannFieldsCalc} "$PREFIX/bin/"
            install -m 755 "$package/lib/libBoltzmann.so" "$PREFIX/lib/"
            if ready; then
                echo "Installed verified programs for $kind"
                COMPILE=no
                break
            fi
        done
    fi
fi

if [ $COMPILE = yes ]
then
    echo "compiling; this takes some minutes"
    if [ "$APT" = yes ]
    then
        M=""; for p in g++ make flex curl ca-certificates bzip2 libfftw3-dev libopenmpi-dev; do need $p || M="$M $p"; done
        [ -z "$M" ] || $SUDO env DEBIAN_FRONTEND=noninteractive apt-get install -y --no-install-recommends $M >> "$LOG" 2>&1 \
            || { tail -n 12 "$LOG"; exit 1; }
    fi
    S="$PREFIX/openfoam-source"; mkdir -p "$S"
    if [ ! -d "$S/OF/src/finiteVolume" ]
    then
        echo "sources of OpenFOAM v1912 for the headers, 45 MB"
        [ -f "$S/of.tar.bz2" ] || curl -fsSL --retry 3 -o "$S/of.tar.bz2" https://archive.ubuntu.com/ubuntu/pool/universe/o/openfoam/openfoam_1912.200626.orig.tar.bz2
        echo "c75ca0f04cc4f49708296c1926cbde9d0138b3fef298fed54270dfe29e2df404  $S/of.tar.bz2" | sha256sum -c -
        mkdir -p "$S/OF"; tar -xjf "$S/of.tar.bz2" -C "$S/OF" --strip-components=1
    fi
    export WM_PROJECT_DIR="$S/OF" WM_PROJECT=OpenFOAM WM_PROJECT_VERSION=v1912 WM_PROJECT_USER_DIR="$PREFIX"
    export WM_DIR="$WM_PROJECT_DIR/wmake" FOAM_SRC="$WM_PROJECT_DIR/src" FOAM_APP="$WM_PROJECT_DIR/applications" FOAM_ETC=/usr/share/openfoam/etc
    case "$(uname -m)" in x86_64) export WM_ARCH=linux64;; aarch64) export WM_ARCH=linuxARM64;; *) export WM_ARCH=linux;; esac
    export WM_ARCH_OPTION=64 WM_LABEL_SIZE=32 WM_LABEL_OPTION=Int32 WM_COMPILER=Gcc WM_COMPILER_TYPE=system WM_COMPILER_LIB_ARCH=64 WM_COMPILE_OPTION=Opt
    export WM_PRECISION_OPTION=DP WM_MPLIB=SYSTEMOPENMPI FOAM_MPI=openmpi-system WM_OPTIONS=${WM_ARCH}GccDPInt32Opt
    export WM_CC=gcc WM_CXX=g++ WM_CFLAGS=-fPIC WM_CXXFLAGS="-fPIC -std=c++11" WM_LDFLAGS=
    export FOAM_LIBBIN=/usr/lib FOAM_EXT_LIBBIN=/usr/lib FOAM_APPBIN=/usr/bin
    export FOAM_USER_LIBBIN="$PREFIX/lib" FOAM_USER_APPBIN="$PREFIX/bin"
    export MPI_ARCH_PATH="$(dirname "$(dirname "$(readlink -f "$(command -v mpicc)")")")" WM_NCOMPPROCS=$(nproc)
    export LD_LIBRARY_PATH="$PREFIX/lib:$LD_LIBRARY_PATH" PATH="$WM_DIR:$PATH"
    {
        [ -x "$WM_PROJECT_DIR/platforms/tools/$WM_ARCH$WM_COMPILER/wmkdepend" ] || (cd "$WM_DIR/src" && ./Allmake)
        for d in OpenFOAM OSspecific/POSIX fileFormats surfMesh meshTools finiteVolume
        do
            [ -d "$FOAM_SRC/$d/lnInclude" ] || wmakeLnInclude "$FOAM_SRC/$d"
        done
    } > "$PREFIX/build-tools.log" 2>&1 || { tail -n 12 "$PREFIX/build-tools.log"; exit 1; }
    rm -rf "$PREFIX/build"; mkdir -p "$PREFIX/build"
    cp -r "$HERE/src" "$HERE/applications" "$HERE/Allwmake" "$PREFIX/build/"
    (cd "$PREFIX/build" && ./Allwmake > "$PREFIX/build.log" 2>&1) || { echo "the compiler stopped; the messages are in $PREFIX/build.log"; tail -n 15 "$PREFIX/build.log"; exit 1; }
    ready || { echo "the new programs do not run: $("$PREFIX/bin/boltzmannFoam" -help 2>&1 | head -n 3)"; exit 1; }
    echo "compiled for this processor"
fi

say "commands"
rm -rf "$PREFIX/app"; cp -r "$HERE/app" "$PREFIX/app"
if [ "$COMPILE" = no ]; then
    touch "$PREFIX/app/boltzmannapp/packaged-0151"
    echo "Packaged solver with five transport schemes. For extended schemes rebuild with --compile."
fi
PY=""
for c in /usr/bin/python3 "$(command -v python3)" /usr/bin/python3.1?
do
    "$c" -c 'import sys, numpy, matplotlib; sys.exit(sys.version_info < (3, 8))' > /dev/null 2>&1 && { PY="$c"; break; }
done
[ -n "$PY" ] || { echo "Python 3 with numpy and matplotlib is missing: sudo apt install python3-numpy python3-matplotlib"; exit 1; }
for c in boltzmannRun boltzmannStudio
do
    [ -f "$PREFIX/app/$c" ] || continue
    printf '#!/bin/sh\nBOLTZMANN_HOME="%s" exec "%s" "%s/app/%s" "$@"\n' "$PREFIX" "$PY" "$PREFIX" "$c" > "$BIN/$c"
    chmod +x "$BIN/$c"
done
# for cases that are set up by hand. The scripts Allrun and Allclean need two files of shell
# functions that Ubuntu leaves out of its OpenFOAM
W="$PREFIX/openfoam"; mkdir -p "$W/bin/tools"
ln -sfn /usr/share/openfoam/etc "$W/etc"; cp "$HERE/tools/openfoam/"*Functions "$W/bin/tools/"
cat > "$PREFIX/env.sh" <<END
export WM_PROJECT_DIR="$W"
export LD_LIBRARY_PATH="$PREFIX/lib:\$LD_LIBRARY_PATH"
export PATH="$PREFIX/bin:\$PATH"
END
case ":$PATH:" in
    *":$BIN:"*) ;;
    *) [ "$BIN" = "$HOME/.local/bin" ] && ! grep -qs 'local/bin' "$HOME/.profile" "$HOME/.bashrc" && echo 'export PATH="$HOME/.local/bin:$PATH"' >> "$HOME/.bashrc"
       echo "open a new terminal, or type: export PATH=\"$BIN:\$PATH\"";;
esac
echo "installed in $PREFIX"
echo
echo "try:   boltzmannRun cylinder --mach 10 --kn 0.25 --wall 500      (about two minutes)"
[ -f "$PREFIX/app/boltzmannStudio" ] && echo "or:    boltzmannStudio                                            (a page in your browser)"
exit 0
