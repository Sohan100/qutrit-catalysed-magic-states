#!/bin/bash
set -x
D=@QCAT_ROOT@/studies/BB/decoders
export PATH=$HOME/.cargo/bin:$PATH
export CARGO_BUILD_JOBS=2
cd $D/src
$D/venv/bin/python -m pip install --no-deps $D/src/dl/tesseract_decoder-0.1.1.dev20261021032048-cp312-cp312-manylinux_2_39_x86_64.whl
nice -n 19 $D/venv/bin/python -m pip wheel --no-deps -w $D/src/wheels $D/src/dl/relay_bp-0.2.2.tar.gz
$D/venv/bin/python -m pip install --no-deps $D/src/wheels/relay_bp-0.2.2-*.whl
$D/venv/bin/python -c "import relay_bp, tesseract_decoder; print('relay', relay_bp.__file__); print('tess', tesseract_decoder.__file__)"
$D/venv/bin/python -m pip list 2>/dev/null | grep -i -E "relay|tesseract|stim|ldpc|sinter"
echo BUILD_DONE
