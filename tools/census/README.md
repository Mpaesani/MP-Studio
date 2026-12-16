# Reproducing the MP240 census

The files here are optional offline audit tools. Studio reads the finished `census.csv`, `isomers.npz` and the preview catalogue. Running Studio never enumerates the full population.

## Counting convention

We count simple, 3-connected cubic plane graphs whose faces are twelve pentagons and N/2 − 10 hexagons. Adjacent pentagons are allowed. An isomorphism may reverse orientation, so a mirror pair contributes one graph. Assign each graph to its full automorphism group once. There is no spiral or geometry filter in the enumeration.

1. [Buckygen 1.1](https://twicaagt.ugent.be/buckygen/) generates the dual spherical triangulations. The filter in `census.h` accepts every graph. It counts by size and automorphism group order and stores the cyclic neighbor orders for graphs with order above one. Order one gives C1 directly.
2. `verify.c` maps a directed edge from a degree-five vertex to each possible image in both orientations. The rotation system forces the extension. It checks the recovered order against Buckygen and measures proper rotations, inversion, mirrors and the orbits of vertices, edges and faces.
3. `check.py` assigns a group from the operations and independently from the stabilizers using [Schwerdtfeger, Wirz & Avery (2015), Fig. 13](https://doi.org/10.1002/wcms.1207). Both classifications use the same recovered automorphisms. The script requires agreement, checks per-partition counts, file sizes and published size totals in the Buckygen guide. Compare the `graphs` column with the unrestricted column of [House of Graphs](https://houseofgraphs.org/meta-directory/fullerenes).
4. `witness.py` rebuilds primal graphs at the upper limit and for gaps in the supplied catalogue. `gaps.py` converts those missing examples to Studio spirals, checks the reconstructed edges and verifies their group and embedding. To reproduce the original gap analysis, supply the v0.4 source tree to `check.py` and `witness.py`. Use v0.5 for `gaps.py` to include the graph-distance fallback for elongated geometries.
5. The separate MP80 pass retains C1 graphs for the small-size index only. `pack.c` tries both traversal directions and every pentagon start, falling back to hexagon starts when needed. It checks the inverse construction against the original map. The least successful sequence of twelve one-based pentagon positions is the canonical code. Each code reconstructs one graph. `index_data.py` requires exactly as many unique codes per indexed group as the audit counted.
6. Each NPZ member is named `N_group`. Sort the 12-byte rows lexicographically, take row differences modulo 256 and transpose. Restore with an unsigned-byte cumulative sum over axis 1 followed by transpose. Group counts in `census.csv` include all large C1 families, which Studio samples on demand.

## Reproduction on a POSIX shell

Use a separate empty working directory with several GB free. Copy the contents of this tools directory there. Install the Studio Python dependencies and set `STUDIO` to the absolute path of the Studio source tree. Use an ordinary Python invocation with assertions enabled and a C compiler with 64-bit file offsets. The enumeration is CPU intensive.

Download and unpack the [Buckygen 1.1 source archive](https://twicaagt.ugent.be/buckygen/buckygen-1.1.zip) in the working directory. We used SHA-256 `c151b33078913bed7f72977821d246c6dda5e01b64a53d963b5f95b65852e634`. Buckygen and compiled executables are external to this repository.

```sh
cp census.h buckygen-1.1/
(echo '#define PLUGIN "census.h"' && sed 's/#define CPUTIME 1/#define CPUTIME 0/' buckygen-1.1/buckygen.c) > buckygen-1.1/census.c
cc -O3 buckygen-1.1/census.c -o census
cc -O3 verify.c -o verify
cc -O3 pack.c -o pack
python run.py 240 144 16
python check.py 240 144 "$STUDIO"
python witness.py 240 "$STUDIO"
python gaps.py 240 "$STUDIO"
sed 's/order==1/order!=1/g; s/nontrivial-/trivial-/g' census.h > buckygen-1.1/trivial.h
sed 's/"census.h"/"trivial.h"/' buckygen-1.1/census.c > buckygen-1.1/trivial.c
cc -O3 buckygen-1.1/trivial.c -o trivial
./trivial -u -S12 42 > trivial.txt 2> trivial.log
python index_data.py 144
```

The value 144 is the number of disjoint res/mod partitions. Keep it consistent across commands. The final parameter 16 to `run.py` is the maximum worker count and can be reduced. The dual size limit for MP240 is 122. The output of `check.py` includes the catalogue comparison in `groups-to-240.csv`. The index build writes the compact CSV and NPZ into the working directory. Compare decoded arrays when using different compression libraries. The statistics support completeness through MP240 only. The census alone makes no prediction of structural stability.
