set -eu
root="$PWD"
mkdir -p native_bin build/native/c2x build/native/bader
tar xf native/sources/c2x.tar.xz -C build/native/c2x --strip-components=1
tar xf native/sources/bader.tar.gz -C build/native/bader
fc=${FC:-gfortran}
cc=${CC:-gcc}
suffix=
link=-static
case "$(uname -s)" in
  Darwin) link="";;
  MINGW*|MSYS*) suffix=.exe;;
esac
make -C build/native/c2x -j2 CC="$cc" DEFS= LIBS= LDFLAGS=
make -C build/native/bader -f makefile.osx_gfortran FC="$fc" LINK="$link"
cp "build/native/c2x/c2x$suffix" "build/native/bader/bader$suffix" native_bin/
