# Attribution and distribution boundaries

## V4 source and synthetic physical bank

The original V4 population and LIF modules are copied from the local project.
Import isolation and original hashes are recorded in
provenance/ORIGINAL_CORE_PROVENANCE.json. The complete copied-file mapping is
provenance/SOURCE_PROVENANCE.json. Frozen baseline/c216 code and parameter
bodies are unchanged; new configuration/CLI modules select existing inputs.

The synthetic A bank is byte-identical to the archived bank used in the
manuscript. The included finite-fiber and disk-contact implementations trace
its mathematical construction; they were not regenerated in this release
check. These local implementations and engineering priors are distinguished
from anatomical calibration. No external forward-model source has been
silently relabeled as MIT. The author explicitly authorized MIT for the new
V4 components and synthetic derived assets on 10 December 2026. Existing
component notices remain unchanged; see LICENSE_STATUS.md for scope.

## EMGSim ordinary wavelet functions

Six function bodies from the supplied EMGSim file are preserved in
src/brain_emg/_vendor/legacy_wavelet.py. The original MIT notices are in
licenses/. The source-file hash and internal version 3.3.0 (in a directory
named 3.3.1) are recorded in licenses/WAVELET_ORIGIN.json. The partial-coherence
wrapper is a later extension and is not attributed as a published original
EMGSim result. Retain the article and software citations from references.bib.
The associated archive version does not establish byte identity with the
locally supplied file or license the complete new V4 chain by implication.

## Comparators

MyoGen-derived synthetic results identify commit
825ef3ae80241bffd1d26198ccb13d2e4f8c32a7 of the AGPL-3.0 project. No MyoGen
source, NEURON binary or mechanism is included. runtime_myogen.py is the local
benchmark adapter and requires a separately obtained comparator environment.
NeuroMotion is cited for context; its source and numerical outputs are not
bundled. This package is not affiliated with those projects.

## Dependencies

NumPy, SciPy, Numba, llvmlite, PyCWT and their transitive dependencies retain
their own terms. The public source archive does not contain dependency wheels
or installed environments. The local verification wheelhouse is separate.
Dependency versions and installed-license metadata are recorded in the
installation verification report. Importing a dependency does not replace
its own terms. The V4 MIT grant is the author's explicit declaration, not
an inference from a dependency or a reused component.

## Human data

No human recording, de-identified participant record, original ADM/FDI sample
or participant-level fitting summary is included. The inherited c216 and EEG
parameter provenance is described in the manuscript. Data-repository citations
are not permission to redistribute human records, and this candidate makes no
such redistribution. Synthetic evidence retains its source-stage attribution.
