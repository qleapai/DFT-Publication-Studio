set -eu
root="$PWD"
mkdir -p native_bin build/native/c2x build/native/bader
tar xf native/sources/c2x.tar.xz -C build/native/c2x --strip-components=1
tar xf native/sources/bader.tar.gz -C build/native/bader
# Repair c2x 2.42's two-operation fallback when building without spglib.
sed -e 's/int i,ik,\*k_break/int i,j,ik,*k_break/' -e 's/for(ik=0;ik<1;ik++)/for(ik=0;ik<2;ik++)/' build/native/c2x/band_plot.c > build/native/c2x/band_plot.fixed
mv build/native/c2x/band_plot.fixed build/native/c2x/band_plot.c
fc=${FC:-gfortran}
cc=${CC:-gcc}
suffix=
make_cmd=make
link=-static
case "$(uname -s)" in
  Darwin) link="";;
  MINGW*|MSYS*) suffix=.exe; make_cmd=mingw32-make;;
esac
"$make_cmd" -C build/native/c2x -j2 CC="$cc" DEFS= LIBS= LDFLAGS=
"$make_cmd" -C build/native/bader -f makefile.osx_gfortran FC="$fc" LINK="$link"
cp "build/native/c2x/c2x$suffix" "build/native/bader/bader$suffix" native_bin/
