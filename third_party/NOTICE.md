# Third-party code

This repository is GPL-3.0 ([`../LICENSE`](../LICENSE)). It includes code from two Apache-2.0 projects, kept under their
own licence ([`LICENSE-Apache-2.0`](LICENSE-Apache-2.0)):

| code | from | where it is here | changes |
|---|---|---|---|
| magic state cultivation (modules `cultiv`, `gen`, `latte`) | C. Gidney, N. Shutty and C. Jones, arXiv:2409.17595, [Strilanc/magic-state-cultivation](https://github.com/Strilanc/magic-state-cultivation) | `studies/R8C_confirm/cultsrc/gsj/src`, `studies/R5C_campaign/cult/gsj/src` | 122 of 123 files as upstream. `src/gen/_viz_gltf_3d.py` makes `pygltflib` optional, marked in the file; the two upstream originals are in `studies/R5F_fix/orig_code/gsj_src_gen`. Our exact-T sampler (`studies/R5C_campaign/cult/cult/src`) imports these modules |
| GARI-NMS decoder core | `my_decoders/hbp_decoder_v2.c` of the code for arXiv:2510.14060 | `studies/BB/decoders/code/gari_hbp_nodebug.c` | one debug `printf` commented out; built as a shared library for our adapter `gari_adapter.py` |

Not included: the decoders the BB decoder study installs from their own sources. `studies/BB/decoders/code` holds only
our build scripts and adapters for them.

| decoder | licence | note |
|---|---|---|
| quantumlib's tesseract-decoder | Apache-2.0 | built from source by `build_tesseract.sh` |
| relay-bp | from PyPI | installed by `build_relay.sh` |
| IonQ's beam search decoder, ionq-publications/BeamSearchDecoder | CC BY-NC-SA 4.0 | non-commercial; fetched and built by `build_beam.sh`, never redistributed here |
