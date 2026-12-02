#!/bin/bash
set -x
D=@QCAT_ROOT@/studies/BB/decoders
while pgrep -f build_tesseract.sh > /dev/null; do sleep 20; done
$D/venv/bin/python -m pip uninstall -y tesseract-decoder
cd $D/src/tesseract-decoder/src && ls -la tesseract_decoder*.so && cd /tmp && OMP_NUM_THREADS=1 $D/venv/bin/python -c "
import sys; sys.path.insert(0, '$D/src/tesseract-decoder/src')
import tesseract_decoder; from tesseract_decoder import tesseract; print('tesseract ok', tesseract_decoder.__file__)"
$D/venv/bin/python -m pip install Cython==3.1.4
cd $D/src/BeamSearchDecoder/decoder && nice -n 19 $D/venv/bin/python setup.py build_ext --inplace 2>&1 | tail -5
cd /tmp && $D/venv/bin/python -c "
import sys; sys.path.insert(0, '$D/src/BeamSearchDecoder')
from decoder.beam_search_decoder import BeamSearchDecoder; print('beam ok')"
cd $D/code && OMP_NUM_THREADS=1 nice -n 19 $D/venv/bin/python points.py build bb72_r6_X_SD6_0.002 bb72_r6_X_SI1000_0.002 bb72_r6_X_SD6_0.001
echo BEAM_BUILD_DONE
