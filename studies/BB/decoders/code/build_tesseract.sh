#!/bin/bash
set -x
D=@QCAT_ROOT@/studies/BB/decoders
while pgrep -f build_relay.sh > /dev/null; do sleep 20; done
$D/venv/bin/python -m pip install cmake==3.31.6
export PATH=$D/venv/bin:$PATH
mkdir -p $D/src/tesseract-build && cd $D/src/tesseract-build
nice -n 19 cmake $D/src/tesseract-decoder -DCMAKE_BUILD_TYPE=Release -DPython_EXECUTABLE=$D/venv/bin/python -DPYTHON_EXECUTABLE=$D/venv/bin/python -DBUILD_TESTING=OFF
nice -n 19 make -j2 tesseract_decoder
ls -la $D/src/tesseract-decoder/src/*.so
echo TESS_BUILD_DONE
