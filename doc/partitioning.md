# Partitioning a mesh across ranks

`ume_partition` reads one serial `.ume` file and writes N per-rank `.ume` files
that together hold the same mesh.  Which zone goes to which rank is chosen by
an interchangeable *method*.  There are eighteen families at the time of
writing, or twenty-one names counting the per-axis `slab` variants, ranging
from `slab` through space-filling curves to METIS and Mt-KaHyPar.  The tool
also measures what each choice costs the kernels: the elements they exchange,
the ranks each rank exchanges them with, and how evenly the work is spread.

`gen_brick` produces a single-rank mesh: `mype = 0` (the number of this rank),
`numpe = 1` (how many there are), every entity `INTERNAL`, empty neighbor
lists.  The only other source of a multi-rank `.ume` set is a DELFI `UmeDump`
converted by `txt2bin`.  `ume_partition` lets the parallel gather/scatter
paths, which UME (Unstructured Mesh Explorations) exists as a proxy app to
exercise, run on a synthetic mesh.

Source: `src/Ume/Partition.{hh,cc}` and `Partition_{Geometric,BFS,METIS,
KaHyPar}.cc` (the methods), `src/Ume/Partition_Graph.{hh,cc}` (the dual graph
and the hypergraph), `src/Ume/Decompose.{hh,cc}` (the mesh splitting),
`src/Ume/Partition_Metrics.{hh,cc}` (what it cost),
`src/Ume/partition_check.{hh,cc}` (cross-rank verification),
`src/Ume/Global_Ids.{hh,cc}` (the side-car), `src/Ume/Comm_Loopback.{hh,cc}`
(N ranks in one process), `src/partition.cc` (the command-line interface, or
CLI), `test/test_partition.cc` and `test/test_loopback.cc` (tests).

`doc/partitioning-plan.md` is the working record of how this was built, what
each commit measured, and which claims had to be weakened against
measurement.  This document describes the current state.

## 1. Vocabulary and notation

The entity kinds and the two naming conventions are defined in
`doc/brick_mesh.md` §1.  In brief: the entities are the point, edge, face and
zone, plus the subzonal corner and side; connectivity maps are named `m:a>b`,
read "the map from `a` to `b`"; and masks are named `pmask`, `zmask` and so on,
and classify an entity as interior, on the physical boundary, or a *ghost*.
*Kernel* means one of the library's mesh operators, in practice the gradient
operators `gradzatp` and `gradzatz`.

UME runs in parallel under the Message Passing Interface (MPI) [MPI Forum
2023], which numbers the processes of a run `0..N-1`.  Each process is a *rank*
and holds one piece of the mesh.  The rest of this document covers how those
pieces are chosen and what the split costs.

| term | what it means here |
|---|---|
| part | one of the N pieces the mesh is cut into.  A part becomes a rank; `--topology` decides which part becomes which rank |
| zone map | the array a method produces: one part number per zone of the serial mesh.  It is the entire output of a method (§3) |
| real | an entity the mesh counts as genuine: `mask >= 1`.  This is the sense the `real` column of the metrics uses |
| boundary | `mask == -1`.  A point, edge or face on the physical boundary is a genuine entity the kernels still visit, on a branch of their own; a zone, corner or side masked `-1` is a phantom standing in for the outside of the mesh (`doc/brick_mesh.md` §6).  Neither is counted `real` |
| ghost | a read-only local copy of a zone, corner or side owned by another rank, carried so that local operators have complete stencils.  Ghosts sit at the end of the local index range with `mask == 0` |
| phantom | a zone, corner or side the kernels skip: `mask < 1`, which covers the ghosts and the boundary zones, corners and sides |
| shared | a point, edge or face that lies on a cut and so exists, as an entity that is not a ghost, on more than one rank |
| SOURCE, COPY | of the several instances of a shared entity, one is the SOURCE and holds the authoritative value; the rest are COPYs |
| `gathscat` | gather-scatter: the exchange that reconciles the instances of a shared entity.  Every COPY sends its contribution to the SOURCE, which combines them (here with `SUM`) and sends the result back |
| element | one entity's worth of data in one message: the unit the communication metrics count, independent of what is being exchanged.  Its size depends on the field: 8 bytes for a `DBLV` (scalar `double`) field, 24 for a `VEC3V` (3-vector) one |
| cut | the surface between two parts.  A *cut face* is an interior face whose two zones went to different parts |
| dual graph | the graph a mesh induces for graph partitioners: a vertex per real zone, an edge per interior face |
| hypergraph, net | the hypergraph a mesh induces for hypergraph partitioners: a vertex per real zone, and a *net* (hyperedge) per point, holding every zone that touches that point |
| λ(*p*) | the *connectivity* of entity *p*: how many parts hold it.  Σ(λ−1) summed over an entity kind is the number of elements that kind puts on the wire per exchange [Çatalyürek and Aykanat 1999] |

## 2. Using it

The options, abridged from `--help`:

```
ume_partition [options] --ranks N <input.ume> <output-base>

  --ranks N            Number of partitions (required)
  --method NAME        Partitioning method [slab]
  --list-methods       Print the methods this build knows about, and exit
  --vertex-weight W    unit | corners | sides [corners]
  --edge-weight W      unit | face-points | face-area [face-points]
  --imbalance F        Allowed heaviest-part to average-part ratio [1.03]
  --seed N             Seed for methods that make random choices
  --ghosts D           none | face | point [face]
  --owner R            low | balanced | hash [low]
  --topology SPEC      Renumber the parts onto a machine, given as x-separated
                       group sizes, leaves first: 4x2 is four ranks per node
                       and two nodes per switch
  --zone-map FILE      Read a zone->part map instead of running a method
  --dump-zone-map FILE Write the zone->part map the method produced
  --metrics            Report what the decomposition costs
  --metrics-csv FILE   Append one row of metrics to FILE, with a header if new
  --comm-matrix FILE   Write the rank-to-rank element counts to FILE
  --global-ids         Also write <output-base>.NNNNN.gid
  --audit              Run mesh_audit on each partition before writing
  --check              Check the partitions against each other and against
                       the serial mesh afterwards
  --no-write           Do everything except write the files
```

A complete run, from generating a mesh to running four ranks on it:

```sh
gen_brick --tet-fraction 0.4 --seed 7 8 6 4 brick.ume
ume_partition --ranks 4 --method block --metrics --check --global-ids \
    brick.ume part
mpiexec -n 4 ume_mpi part
```

This leaves `part.0000{0,1,2,3}.ume` and their `.gid` side-cars.  With
`--no-write` the output base is omitted and nothing is written, which is the
form a method sweep uses.  Arguments that start with `--kokkos-` are passed
through to `Ume::initialize()`.

| exit status | meaning |
|---|---|
| 0 | success |
| 1 | a partition failed `--audit`, or an unexpected error |
| 2 | the command line, the method, `--topology` or the input mesh was rejected |
| 3 | a file cannot be opened, read or written, or the input mesh has an array of the wrong length |
| 4 | a partition read back differs from the one written |
| 5 | `--check` failed |

Once a partition fails the audit, it and the partitions after it are not
written, and `--check` is skipped.

From C++, with no files involved.  The method and the decomposition are
separate layers, and the tests use them separately:

```c++
#include "Ume/Partition.hh"
#include "Ume/Decompose.hh"

Ume::Part::Options opt;
opt.nparts = 4;

Ume::Part::Zone_Map z2r;
Ume::Part::make("block")->assign(src, opt, z2r);

auto const d = Ume::Part::build_decomposition(src, z2r, opt.nparts);

Ume::SOA_Idx::Mesh rank2;
Ume::attach_serial_transport(rank2);
Ume::Part::extract(src, d, 2, rank2);
```

`build_decomposition` holds the layout of every rank at once, because rank R's
`mySrcs` needs to know what local index a shared entity has on rank P.
`extract` produces one mesh at a time, so the driver holds one partition at a
time.  The exception is `--check`, which keeps them all and says so in its help
text.

## 3. The parallel model

A `Partitioner` decides one thing: which part each real zone belongs to.
Everything downstream (ownership of the points, edges and faces on a cut, the
ghost layer, the local renumbering, the neighbor lists) is a function of the
resulting `Zone_Map` alone.  That narrow contract makes the methods
interchangeable, and it lets a zone map be dumped to a file and read back so
that the two layers can be tested separately.

### Ghosts and shared entities

Zones, corners and sides are strictly partitioned: each belongs to exactly one
rank.  A rank imports a layer of its neighbors' zones, with their corners and
the sides on the cut, as *ghosts*, which sit in the trailing part of the index
range with `mask == 0`.

Points, edges and faces on a cut are not ghosts.  They are duplicated into the
index range below `local_size()` on every rank that touches them.  One instance
is designated the SOURCE and the rest are COPYs, and the kernels reconcile them
with `gathscat`.  The file format has a structure for each mechanism:
`cpy_idx`/`src_pe`/`src_idx`, which say where each imported entity comes from,
are indexed by *ghost offset*, while the neighbor lists `myCpys`/`mySrcs` carry
the shared entities.  A decomposition needs both.

One consequence: a shared point that a rank holds but does not source is a COPY
below `local_size()` and is not a ghost, so `owner[g] != r` does not mean
"ghost on r".

### The ghost layer

The ghost layer is part of the mesh structure, and operators beyond the two
kernels here rely on it for complete stencils.  `ume_partition --check` holds
every ghost to the serial mesh.

The kernels here are correct without it: `gradzatz` sums over corners with
`cmask >= 1`, then does `points.gathscat(SUM, ...)`.  The audit fails without
it: each (face, edge) must have two sides, each the other's `m:s>s2`, and a
cut face has one.  `Auditor::ranges` requires every corner, ghosts included,
to have `m:c>p` in range and `m:c>z >= 0`.

`--ghosts none` turns the layer off, as a diagnostic.  A cut side is then its
own `m:s>s2`, because `calc_face_area` reads `side_type(s2)` unchecked; any
other side map `extract` cannot resolve becomes -1.  The audit reports "side N
is its own s2"; the tests show that a cut face keeps one side and that each
face a rank computes still gets its full area.

### What a rank imports

`--ghosts face` (the default) imports every real zone sharing a face with a
local zone; `--ghosts point` every real zone sharing a point.  A boundary zone
is never a ghost.  Both use one rule for what comes with a ghost zone: import
every side of the zone whose face this rank already holds, and every corner
whose point this rank already holds.  For face adjacency that is the ring of
sides on each cut face.  The same rule covers point adjacency, and it
guarantees that there are no ghost points, edges or faces.

### Who sources a shared entity

`--owner low` gives a shared entity to the lowest-numbered rank holding it.
The choice is deterministic, and every rank arrives at it independently, so
nothing has to be negotiated.  It concentrates SOURCE duty on low ranks, so
`--owner balanced` (whichever candidate is so far sourcing the fewest of that
kind) and `--owner hash` exist to measure against.

### Which rank a part is given

The method decides which zones go together.  It says nothing about where the
parts sit on a machine, and the launcher numbers ranks `0..N-1` however it
likes.  `--topology` renames the parts so that heavy neighbors land close
together.  It models the machine as a tree of equal-sized groups over
consecutive rank numbers: `4x2` is four ranks per node and two nodes per
switch, and a trailing level covering everything is implied.  The cost it
minimizes is *element-hops*: the elements one exchange sweep puts on the wire,
each weighted by how many levels of the tree it has to climb.

This is the topology-mapping problem, and the implementation is the standard
greedy heuristic for it [Hoefler and Snir 2011]: seed with the busiest part,
then repeatedly take the unplaced part most strongly tied to the parts already
placed and give it the free rank that costs least, then swap pairs of parts as
long as a swap lowers the cost.  Stated exactly, the problem
is a quadratic assignment problem [Koopmans and Beckmann 1957], which is
NP-hard, so the result is not guaranteed to be optimal (§9).

The machine model is deliberately coarse.  A real network is not a balanced
tree, its distances are not integers, and the rank-to-node mapping is set by
the scheduler and not by the hardware, so a more detailed model would be more
precise without being more accurate.  The tree captures the largest effect:
whether traffic stays inside a node or leaves it.

Renaming the ranks changes one thing besides the names.  The zones that were
together are still together, so `point lambda-1`, the cut faces, the load
balance and the total on the wire are identical.  But `--owner low` names the
SOURCE of a shared entity by rank *number*, so an entity held by three ranks is
a star centred on the lowest-numbered of them, and renaming moves the centre.
The comm matrix changes shape while its total stays the same.  The placement is
therefore chosen from one matrix, the decomposition is rebuilt and re-measured,
and the new numbering is kept only if the measured cost fell.  Both figures
printed are measurements.

Most methods here gain nothing from it.  On an 8×6×4 `--tet-fraction 0.4` brick
at sixteen ranks and `4x2`, `slab-x`, `block`, `hilbert`, `bfs-kl`, `metis-*`
and `kahypar-det` all keep the numbering they produced.  A method that splits
recursively numbers its parts so that a contiguous block of ranks is a
contiguous piece of mesh, which is the shape of the machine tree.  Placement
pays where the numbering follows something else: `linear`, which numbers by
zone index, goes from 5150 element-hops to 4063, and `random` from 19099 to
17452.

### A cut is not a boundary

Points on a cut keep their interior mask, and no phantom sides are invented for
cut faces.  Marking them would make `VAR_point_norm` and the boundary branch of
`gradzatp` subtract an outward normal that is not there, and the gradient would
be wrong along every partition boundary with nothing to report it.

## 4. Conventions

### File naming

Partition files are named `<output-base>.%05d.ume`, and the side-cars
`<output-base>.%05d.gid`.  `ume_mpi` takes the base and appends the suffix
itself; `ume_serial` takes the file names.

### Local index order

The local index order is `(is_ghost, global index)` lexicographic for every
entity kind: locals first in ascending serial order, then ghosts in ascending
serial order.  Plain ascending order would not do, because a ghost zone is an
ordinary real zone on another rank and its global index interleaves with the
local ones.  Two things follow.  First, `mask == 0` and
`index >= local_size()` mean the same thing, which the library assumes
throughout.  Second, at `--ranks 1` the map is the identity, so a one-rank
partition is bit-identical to its input.  That makes
`mpiexec -n 1 ume_mpi --dump-grad` a serial reference computed by the same
binary along the same code path, so there is no second implementation to keep
in step.

### Stored maps only

Only stored maps are written.  Everything derived (`m:z>c`, `zcoord`,
`point_norm` and the rest) is left for the Datastore (`doc/datastore.md`) to
work out, so a partition goes through the same code paths as any other mesh
read from a file.

### The zone map

The zone map (`--dump-zone-map`, `--zone-map`) is one integer per line, one
line per zone of the serial mesh in index order: the part number for a real
zone, `-1` for one that is not real.  A boundary zone follows the real zone it
hangs off.  The decomposition makes that assignment, so a method does not.

### The `.gid` side-car

The `.gid` side-car records the global identifier (GID) of each local entity,
which is its index in the serial mesh.  It is text, one section per entity
kind, and is written only when asked for, because the `.ume` format has no
place to record such a thing and adding one would change what every existing
file means:

```
ume_gid 1
mype 1
numpe 4
point 107 0
18 27 28 29 30 31 36 37 38 39
40 45 46 47 48 49 54 55 56 57
...
```

Each header is the kind name, the number of entities that are not ghosts
(`local_size()`) and the number of ghosts; the indices follow in local index
order, so the ones that are not ghosts come first.  Nothing in the library
depends on the side-car.  It exists so that a partitioned run and a serial run
can be lined up entity for entity, and it is text because a person reads it
when a comparison disagrees.

### The comm matrix

The comm matrix (`--comm-matrix`) is `--ranks` comma-separated rows: row
`from`, column `to`, elements sent per exchange sweep over every kind.

```
0,302,180,7
191,0,13,172
111,9,0,248
0,118,166,0
```

The matrix is not symmetric, because an element is charged to the direction it
moves in.

## 5. The methods

`--list-methods` reports what *this* build can run; the table below is what the
source knows about.  A misspelled name and one whose library is missing are
reported differently, so a sweep script can tell "you typed it wrong" from
"this machine does not have it".

The `based on` column cites the algorithm each method implements; full entries
are in the References.  `none` in that column means the method is a naming or
an ordering convention with no published algorithm behind it.

| method | what it does | based on | needs |
|---|---|---|---|
| `linear` | contiguous ranges of the input zone numbering | none | none |
| `slab`, `slab-x/y/z` | slabs normal to the longest extent, or to a named axis | none | none |
| `block` | a grid of boxes, shaped to the extents of the mesh | none | none |
| `pencil` | columns spanning the shortest extent | none | none |
| `rcb` | recursive coordinate bisection (RCB): each cut normal to the piece's longest axis | [Berger and Bokhari 1987], [Williams 1991] | none |
| `rib` | recursive inertial bisection (RIB): each cut normal to the piece's principal axis, the dominant eigenvector of its coordinate covariance | [Simon 1991] | none |
| `morton` | equal runs of a Morton (Z-order) curve | [Morton 1966], [Warren and Salmon 1993] | none |
| `hilbert` | equal runs of a Hilbert curve | [Hilbert 1891], [Skilling 2004] | none |
| `roundrobin` | the i'th real zone to part `i % nparts` | none | none |
| `random` | a shuffle determined by the seed | [Durstenfeld 1964], [Steele et al. 2014] | none |
| `bfs` | parts grown outwards along the dual graph, each from a seed a breadth-first search (BFS) puts out on the rim of what is left | [Farhat 1988] | none |
| `bfs-kl` | the same, with each cut refined by Kernighan-Lin (KL) swaps | [Kernighan and Lin 1970] | none |
| `metis-kway-cut` | METIS k-way, minimizing the weight of the cut faces | [Karypis and Kumar 1998b] | METIS |
| `metis-kway-vol` | METIS k-way, minimizing its communication-volume proxy | [Karypis 2013] | METIS |
| `metis-rb` | METIS recursive bisection of the dual graph | [Karypis and Kumar 1998a] | METIS |
| `kahypar` | Mt-KaHyPar, minimizing the points on the wire | [Gottesbüren et al. 2021] | Mt-KaHyPar |
| `kahypar-quality` | the same with flow-based refinement; slower | [Gottesbüren et al. 2024] | Mt-KaHyPar |
| `kahypar-det` | the same, reproducibly, at some cost in quality | [Gottesbüren and Hamann 2022] | Mt-KaHyPar |

The library methods are *multilevel*: they coarsen the graph or hypergraph by
merging vertices, partition the small version, and then uncoarsen it, refining
the cut at each level.  That scheme is why they beat the direct methods on
quality, and [Buluç et al. 2016] is a readable survey of it.

`bfs` and `bfs-kl` are the only methods that use neither coordinates nor a
library.  `bfs` grows each half of a bisection outwards and cannot go back.
`bfs-kl` then walks the boundary `bfs` left, swapping one zone from each half
at a time.  It swaps pairs, not single zones, because the balance the built-in
methods promise leaves no room for a move that is not weight-neutral.

What the refinement is worth depends on how much the growth got wrong.  Summed
over 2, 3, 4, 8 and 16 parts of an 8×6×4 brick at `--tet-fraction 0.4`, where
the zones differ eightfold in weight, `bfs` duplicates 783 points, `bfs-kl` 707
and `block` 718.  The tenth that refinement wins back takes the method from
behind `block`, which reads the coordinates, to ahead of it.  On the same brick
with no tets the refinement is worth a hundredth (700 against 694), because a
box cut into boxes leaves a greedy method little room to go astray.  Neither
figure holds at every single part count: the sweep in §6 is one such point,
and there `block` is still ahead.

`roundrobin` and `random` are included as worst cases, and each is the worst
case of a different half of the cost model: `random` reliably reaches the
complete communication graph, while `roundrobin` moves more volume when it
does not alias with the mesh.  A method that is bad only on average has to be
judged from a sweep, because a single run can land on a good case.

### Determinism

Every method is reproducible from `--seed`, with one documented exception:
`kahypar` and `kahypar-quality` refine in parallel and race, so the same seed
on the same mesh gives a different partition run to run.  `kahypar-det` is the
reproducible preset, and uses an algorithm designed for that
[Gottesbüren and Hamann 2022].  In the measurements taken here determinism did
not cost quality: `kahypar-det` ties `kahypar-quality`'s midpoint and beats the
fast preset outright.  Nothing guarantees that on another mesh.

`random` uses its own shuffle, SplitMix64 [Steele et al. 2014] with
Fisher-Yates [Durstenfeld 1964].  Neither `std::shuffle` nor
`std::uniform_int_distribution` has a specified algorithm, so with them the
same seed would give different partitions under libstdc++ and libc++, and
`--seed` would reproduce a run only on the machine that made it.

### Balance

Every built-in method but `roundrobin` aims each part at a cumulative-*weight*
boundary.  The methods that split a sorted order land within one zone's weight
of the mean by construction.  `bfs` and `bfs-kl` grow each region until it
reaches the same boundary, under limits on how many zones a region may hold,
so a few very heavy zones can push a part off the bound.  `roundrobin` deals
the zones out by count and ignores their weight.  The tests hold every
built-in method to the one-zone bound on their own mesh.

METIS balances to a ratio and reaches it heuristically, so it can miss that
bound, and does, while honouring `--imbalance`.  The test file states each
family's own bound; the built-in bound does not apply to a library method.

## 6. How to read the metrics

`--metrics` computes everything from the decomposition and the serial mesh
alone.  No partition mesh is built, so sweeping a dozen methods across a dozen
rank counts with `--no-write` is cheap, and the numbers are available before
deciding whether a split is worth writing out.

```
Decomposition metrics for 4 parts
  kind      serial    real  min load  max load   imbal    ghost  lambda-1  nbrs
  point        315     105        98       107   1.052        0        92     3
  edge         930     498       270       281   1.026        0       165     3
  face         903     679       241       250   1.021        0        76     3
  zone         511     287        70        74   1.031      128       128     3
  corner      2704    1840       456       464   1.009      506       506     3
  side        6560    5696      1420      1432   1.006      550       550     3
  cut faces:           76 of 679 interior, 275 points on them
  neighbors:           max 3, mean 3.00
  surface/volume:      max 0.45, mean 0.43
  point lambda-1:      92, about 8096 bytes on the wire per gradzatz
  elements exchanged:  1517 in one direction of one sweep over every kind
```

`point lambda-1` is the main figure.  A point held by λ(*p*) ranks needs
λ(*p*)−1 copies, and each copy is one element in one direction of
`points.gathscat`, so Σ(λ−1) is exactly the number of point elements on the
wire.  `gradzatz` does a `DBLV` and a `VEC3V` gathscat plus a `VEC3V` scatter,
so the byte figure beside it is about 88 Σ(λ−1): 2×8 for the scalar gathscat,
2×24 for the vector one and 24 for the one-way scatter.  It is printed so that
it can be set beside a measured run time.

`nbrs` measures the other half of the cost, the part that latency bounds.  A
scattered zone map drives `max_neighbors` to N−1 while a blocked one holds it
near 26, at very similar volume.  In the sweep below `slab` moves 56% more
elements than `block` and talks to fewer ranks.  Which of the two costs more
depends on the machine.

The `load` columns do not count what `real` counts.  For points, edges and
faces, load is everything a rank holds, because `gradzatp` visits every point a
rank holds and takes the `mask == -1` branch on the boundary ones.  For zones,
corners and sides it is the real count, because a `mask < 1` zone is a phantom
the kernels skip.  The difference is large on a small mesh: on a 4×3×2 brick
only six of sixty points are real, so a point imbalance taken over `real` would
measure the mesh's surface and say little about the decomposition.

Both `cut_face_points` and `point lambda-1` are reported.  A point on several
cut faces is charged once per face by the first and once in total by the
second.  That difference is the difference between what a graph edge cut
minimizes and what goes on the wire, which the hypergraph model was introduced
to fix [Çatalyürek and Aykanat 1999], [Hendrickson and Kolda 2000].  It is the
reason the hypergraph methods beat the graph ones.

`interior_faces` counts the faces with a real zone on each side, cut or not.
It is a property of the mesh and is the same for every method, which makes
`cut faces: 76 of 679` a fraction that can be compared across methods.

### A sweep

`--metrics-csv` appends one row per run, with a header if the file is new, so a
sweep is a shell loop and the result is directly plottable:

```sh
for m in $(ume_partition --list-methods | awk '{print $1}'); do
  ume_partition --ranks 8 --method "$m" --metrics-csv sweep.csv \
      --no-write brick.ume
done
```

On the 8×6×4 brick at `--tet-fraction 0.4` above, eight parts, seven of the
nineteen columns:

| method | zone_imbalance | cut_faces | point_lambda1 | max_neighbors | mean_neighbors | comm_elems |
|---|---|---|---|---|---|---|
| `kahypar-quality` | 1.087 | 134 | 169 | 6 | 3.75 | 2720 |
| `metis-kway-cut` | 1.087 | 129 | 169 | 6 | 4.50 | 2675 |
| `kahypar-det` | 1.087 | 134 | 170 | 5 | 3.50 | 2728 |
| `metis-rb` | 1.115 | 132 | 171 | 5 | 3.50 | 2704 |
| `block`, `pencil` | 1.059 | 145 | 179 | 5 | 3.50 | 2889 |
| `rcb` | 1.059 | 150 | 185 | 5 | 4.00 | 2971 |
| `morton` | 1.087 | 148 | 194 | 7 | 6.00 | 3004 |
| `hilbert` | 1.143 | 155 | 195 | 7 | 5.50 | 3081 |
| `bfs-kl` | 1.115 | 158 | 200 | 7 | 4.75 | 3168 |
| `rib` | 1.087 | 161 | 202 | 6 | 4.75 | 3158 |
| `metis-kway-vol` | 1.087 | 150 | 203 | 6 | 4.00 | 3037 |
| `bfs` | 1.059 | 174 | 225 | 7 | 5.25 | 3492 |
| `slab` | 1.059 | 228 | 260 | 4 | 3.00 | 4514 |
| `linear` | 1.143 | 227 | 293 | 6 | 4.25 | 4692 |
| `roundrobin` | 1.003 | 588 | 927 | 7 | 7.00 | 12597 |
| `random` | 1.059 | 602 | 977 | 7 | 7.00 | 13164 |

Four things stand out.  `bfs-kl` moves three places up the table from `bfs` and
pays for it in balance, 1.115 against 1.059: the refinement is allowed to spend
the slack the growth left unspent, and a swap of two zones of different weight
spends some.  `metis-kway-vol` optimizes a volume proxy and loses to
`metis-kway-cut` on `point_lambda1`, on this mesh and on every other one
measured here.  Its objective is vertex-based, and the gap between that
objective and Σ(λ−1) is the gap the hypergraph closes.  `roundrobin` has the
*best* balance in the table and moves more than four times the elements of the
methods at the top.  Finally, the top of the table is close: one mesh at one
part count separates `kahypar-quality` from `block` by 6%.  For that reason the
margin claims in the tests are made on a larger mesh summed over several part
counts, and the racing presets are never pinned to a number.

## 7. Verification

Verification has five layers, listed weakest first.  The first three check
bookkeeping.  Only the last two could catch a decomposition that is well formed
and still wrong.

1. `--audit` runs `mesh_audit` on each partition before writing.  Every
   partition of every mesh in the test sweep passes it.  Two of its checks were
   changed for partitions: the facet check counts ghost sides, and the
   unit-normal check skips shared boundary points when the transport makes no
   exchanges, as `ume_partition`'s and `ume_serial`'s does not: `point_norm` is
   summed across the ranks that share a point, so one rank alone has only part
   of it.  `test_loopback.cc` audits a partition with the exchanges made.
2. `--check` (`check_partitions`) compares the ranks against each other, which
   the audit cannot do: the entity a `src_idx` names lives in a mesh the audit
   never sees.  It has four groups of checks, the strongest last.  The neighbor
   lists pair up.  The pairing is positional, which matters because
   `Comm::Buffers` packs and unpacks by position, so lists that agree in length
   and disagree in order silently permute the data on the wire.  Ghost sources
   are real.  And the ranks reassemble into the serial mesh with nothing lost
   or double-counted.  These identify an entity by its coordinates; then
   `check_decomposition`, given the decomposition, compares every stored map,
   ghost record and neighbor-list position with the serial mesh's by index,
   and each rank's ghosts with the ones its ghost depth defines.
3. `ume_serial --audit part.00000.ume ...` does both from an unrelated program
   that reads the files back, short of what needs the serial mesh: the
   reassembly and `check_decomposition`.  Handed a *partial* set, it says so
   and skips the cross-rank check; it does not fail it.  It skips it as well
   when a rank has an array of the wrong length, which that rank's audit has
   already reported; both cross-rank checks also refuse such a mesh
   before anything else, whoever calls them.
4. The loopback transport runs every rank of a decomposition in one process and
   compares the partitioned gradient against the serial one.  It needs no MPI,
   no `mpiexec` and no files, so it runs in every build, over every method at
   N ∈ {1,2,3,5}.
5. `mpiexec -n N ume_mpi --compare` makes the same comparison under MPI.
   `mpiexec -n 1 ume_mpi --dump-grad ref` writes the reference; `--compare ref`
   reads back which field that run differentiated, and which zone it spiked,
   so both runs differentiate the same field, and the `.gid` side-cars line
   the answers up zone for zone.

`ume_mpi --field` chooses the field.  The default, `spike`, is zero but in
one interior zone of each rank, so its gradients are zero outside that zone's
stencil: an exchange that went wrong away from the spike leaves the comparison
green.  `quadratic` is `x² + 2y² + 3z² + 5xy + 7yz + 11zx` of each zone's
center, nonzero everywhere, and its gradient is different at every zone of a
brick, so every rank boundary carries a nonzero exchange that the comparison
checks.  It uses only `+` and `*`, and on a `gen_brick` mesh with the default
origin and spacing every real zone's center and value are exact, so they do
not depend on the rank count or on the order of any sum.  A boundary zone on a
triangular face has its center in thirds, but no gradient reads its value.

The reference is text.  Version 1, which `--field spike` writes:

```
ume_grad 1
spike <serial index of the spiked zone>
zones <count>
<serial index> <gradient x> <y> <z>     one line per real zone
```

Version 2, which `--field quadratic` writes, adds a line naming the field after
the version, and its `spike` line is `-1`, since it spikes no zone:

```
ume_grad 2
field quadratic
spike -1
zones <count>
...
```

A version 2 reference may also say `field spike`, with the spiked zone's
index; it reads as version 1, and nothing writes one.  `--compare` takes the
field from the reference; a `--field` that contradicts it is a usage error.

All five layers check meshes that this project generated, so those meshes agree
with this project's conventions by construction.  The checkers themselves are
calibrated against reference data: meshes the reference application wrote and
`txt2bin` converted, where a disagreement means the checker is wrong.  The
reference meshes are too large to carry in the tree, so the tests that read
them are registered only when asked for:

```sh
cmake -DUME_DATA_DIR=/path/to/UME-data ...
ctest -R reference_audit
```

Every directory under `UME_DATA_DIR` holding `.ume` files becomes one test,
given every file of that directory at once, so a multi-rank dataset gets the
cross-rank comparison as well as a per-rank audit.  The tests take minutes:
these are meshes of tens of millions of sides.

Both numerical comparisons use a relative, nonzero tolerance.  Partitioning
reorders the accumulation in `gradzatz`, and addition in floating point is not
associative, so a reordered sum is a different sum [Goldberg 1991].  `gradzatz`
also accumulates its point sums with `Kokkos::atomic_add` [Trott et al. 2022]
in every backend but Serial, so the *reference* itself is reproducible only to
roundoff.  An exact comparison would be wrong even at one rank, where the
partition is the input mesh.  In practice the disagreement is about one unit in
the last place (ulp): a relative error near 2e-16 in the test suite's
three-rank comparison, against a tolerance of 1e-12.  `ume_mpi --compare`
prints the worst error and the error allowed for any run.

## 8. Optional libraries

Neither library is required.  A build with neither is a supported
configuration whose tests must pass, and it says what it covered:
`--list-methods` drops the methods it cannot run, and the CTests that need a
library are not registered, with a `message(STATUS ...)` at configure time
saying so.  The Catch2 tests are a single binary covering both configurations,
so they test `Method::available` at *runtime* and ctest reports the ones that
cannot run as `Skipped`.  All four configure combinations are built and run
before a library commit lands.

| | METIS | Mt-KaHyPar |
|---|---|---|
| what it is | multilevel graph partitioner [Karypis and Kumar 1998a] | Multi-Threaded Karlsruhe Hypergraph Partitioner [Gottesbüren et al. 2024] |
| version used here | 5.1.0 | 1.6.2 |
| licence | Apache-2.0 | MIT |
| found by | `cmake/pkgs/METISSupport.cmake` (`SimplePkg`) | `cmake/pkgs/KaHyParSupport.cmake` (`find_package(MtKaHyPar CONFIG)`) |
| disabled with | `-DCHECK_METIS_DONE=TRUE -DMETIS_NOT_FOUND=TRUE` | `-DCMAKE_DISABLE_FIND_PACKAGE_MtKaHyPar=ON` |

Both licences are permissive and compatible with UME's BSD-3, and both
libraries are linked, not vendored, so no third-party source is in this tree.

`KaHyParSupport.cmake` is the one `pkgs/` module that does not use `SimplePkg`:
upstream ships a config package, and `libmtkahypar` links oneTBB (Intel's
oneAPI Threading Building Blocks) transitively, which a bare
header-and-library probe would not carry.  METIS's `SimplePkg` caches its
result in `CHECK_METIS_DONE` and will not re-probe, so a tree configured
without it has to be a throwaway; the Mt-KaHyPar switch has no such
restriction.

Mt-KaHyPar is in neither Spack's builtin repo nor Homebrew, so
`scripts/spack-repo/` carries a package for it as a stopgap:

```sh
spack repo add --scope=user scripts/spack-repo/spack_repo/ume
spack install mt-kahypar
```

Its README says why each line of the recipe is there, including why oneTBB
forces the whole stack to clang on macOS.  That problem is specific to macOS
(gcc + oneTBB is the supported combination on Linux), and a clang-built
`libmtkahypar` linked from g++ works, because the C application programming
interface (API) is `extern "C"` over plain-old-data (POD) types.

### Why the hypergraph

METIS partitions the dual graph: a vertex per real zone, an edge per interior
face.  Minimizing the weight of the cut edges minimizes cut *faces*, which is a
proxy for what UME moves.

The proxy is inexact for a well-known reason [Çatalyürek and Aykanat 1999],
[Hendrickson and Kolda 2000]: an edge cut counts each cut face separately, but
a point shared by four cut faces is still one point, sent once.  METIS's own
`metis-kway-vol` objective addresses this from the vertex side, so in §6's
table it optimizes something close to, but not equal to, the number of elements
on the wire.

Mt-KaHyPar partitions a hypergraph: a vertex per real zone, and a net per point
holding the zones that touch it.  Its connectivity objective is Σ(λ−1) over the
nets, which is `point lambda-1`, net for net.  The tests check that equality in
every build, over every method and part count, by computing it from the
hypergraph and from the decomposition by two paths that share no code.

`--edge-weight` weighs faces and has no meaning for a hypergraph whose nets are
points, so `build_zone_hypergraph` ignores it and every net weighs 1.  With
every net at weight 1 the objective *equals* the element count on the wire.

## 9. Limitations

The input must be a serial mesh: one rank, no ghosts, no exchange lists.
Repartitioning an already-decomposed set, and partitioning a mesh too large for
one process, are both out of scope; `build_decomposition` throws on any other.

`--topology` places the parts on a tree of equal-sized groups and nothing
finer.  A machine whose nodes are not all the same size, or whose network is
not a tree, cannot be described to it.  The placement is a heuristic for a
quadratic assignment problem and may not find the optimum.  At eight parts,
where brute force over all 40320 permutations is affordable, it found the
optimum in fourteen of the sixteen cases checked and came within one percent in
the other two.  The only guarantee is that the measured cost never rises.

The launcher is not told about the placement.  The renaming assumes rank *r*
goes where the spec says rank *r* goes.  That is set by `--map-by` on the
`mpiexec` command line, and the user has to get it right.

`bfs-kl` refines each bisection as it is made and never revisits it.  A
refinement pass over the *finished* k-way partition, which could move a zone
between any two parts and not only across the cut that separated them, is not
implemented, and it is where the rest of the gap to the library methods is.

`--imbalance` is passed through to the library methods and honoured by them.
The built-in methods ignore it and balance as §5 describes.

## References


### Graph and hypergraph partitioning

- [Buluç et al. 2016] A. Buluç, H. Meyerhenke, I. Safro, P. Sanders and
  C. Schulz, "Recent advances in graph partitioning," in *Algorithm
  Engineering*, Lecture Notes in Computer Science 9220, 117–158, Springer,
  2016.  A survey of the multilevel scheme the library methods use; the
  readable entry point for this section.
- [Çatalyürek and Aykanat 1999] Ü. V. Çatalyürek and C. Aykanat,
  "Hypergraph-partitioning-based decomposition for parallel sparse-matrix
  vector multiplication," *IEEE Transactions on Parallel and Distributed
  Systems* 10(7), 673–693, 1999.  The Σ(λ−1) connectivity metric, and why an
  edge cut is not a communication volume.
- [Hendrickson and Kolda 2000] B. Hendrickson and T. G. Kolda, "Graph
  partitioning models for parallel computing," *Parallel Computing* 26(12),
  1519–1534, 2000.  What the standard graph model does and does not measure.
- [Kernighan and Lin 1970] B. W. Kernighan and S. Lin, "An efficient heuristic
  procedure for partitioning graphs," *Bell System Technical Journal* 49(2),
  291–307, 1970.  The pairwise-swap refinement `bfs-kl` runs over each cut.
- [Farhat 1988] C. Farhat, "A simple and efficient automatic FEM domain
  decomposer," *Computers & Structures* 28(5), 579–602, 1988.  The
  greedy/breadth-first region growth `bfs` implements.

### Geometric methods

- [Berger and Bokhari 1987] M. J. Berger and S. H. Bokhari, "A partitioning
  strategy for nonuniform problems on multiprocessors," *IEEE Transactions on
  Computers* C-36(5), 570–580, 1987.  Recursive coordinate bisection.
- [Simon 1991] H. D. Simon, "Partitioning of unstructured problems for parallel
  processing," *Computing Systems in Engineering* 2(2–3), 135–148, 1991.
  Inertial and spectral bisection compared on unstructured meshes.
- [Williams 1991] R. D. Williams, "Performance of dynamic load balancing
  algorithms for unstructured mesh calculations," *Concurrency: Practice and
  Experience* 3(5), 457–481, 1991.  Orthogonal recursive bisection, which
  `rcb` is, measured against spectral bisection and simulated annealing on
  unstructured meshes.
- [Hilbert 1891] D. Hilbert, "Ueber die stetige Abbildung einer Linie auf ein
  Flächenstück," *Mathematische Annalen* 38(3), 459–460, 1891.
- [Morton 1966] G. M. Morton, *A Computer Oriented Geodetic Data Base and a New
  Technique in File Sequencing*, technical report, IBM Ltd., Ottawa, 1966.  The
  Z-order interleaving `morton_index` computes.
- [Skilling 2004] J. Skilling, "Programming the Hilbert curve," *AIP Conference
  Proceedings* 707, 381–387, 2004.  The `AxestoTranspose` algorithm
  `hilbert_index` implements.
- [Warren and Salmon 1993] M. S. Warren and J. K. Salmon, "A parallel hashed
  oct-tree N-body algorithm," in *Proceedings of Supercomputing '93*, 12–21,
  ACM/IEEE, 1993.  Space-filling-curve orderings used as a domain
  decomposition.

### Libraries

- [Karypis and Kumar 1998a] G. Karypis and V. Kumar, "A fast and high quality
  multilevel scheme for partitioning irregular graphs," *SIAM Journal on
  Scientific Computing* 20(1), 359–392, 1998.  METIS and its multilevel
  recursive bisection.
- [Karypis and Kumar 1998b] G. Karypis and V. Kumar, "Multilevel k-way
  partitioning scheme for irregular graphs," *Journal of Parallel and
  Distributed Computing* 48(1), 96–129, 1998.  The direct k-way formulation
  `metis-kway-*` uses.
- [Karypis 2013] G. Karypis, *METIS: A Software Package for Partitioning
  Unstructured Graphs, Partitioning Meshes, and Computing Fill-Reducing
  Orderings of Sparse Matrices, Version 5.1.0*, University of Minnesota, 2013.
  Where `METIS_OBJTYPE_VOL`, the communication-volume proxy, is defined.
- [Gottesbüren et al. 2021] L. Gottesbüren, T. Heuer, P. Sanders and S. Schlag,
  "Scalable shared-memory hypergraph partitioning," in *Proceedings of ALENEX
  2021*, 16–30, SIAM, 2021.  Mt-KaHyPar's default preset.
- [Gottesbüren and Hamann 2022] L. Gottesbüren and M. Hamann, "Deterministic
  parallel hypergraph partitioning," in *Euro-Par 2022*, Lecture Notes in
  Computer Science 13440, 301–316, Springer, 2022.  The `DETERMINISTIC` preset
  `kahypar-det` selects.
- [Gottesbüren et al. 2024] L. Gottesbüren, T. Heuer, N. Maas, P. Sanders and
  S. Schlag, "Scalable high-quality hypergraph partitioning," *ACM Transactions
  on Algorithms* 20(1), article 9, 2024.  The framework as a whole, including
  the flow-based refinement `kahypar-quality` turns on.

### Task placement

- [Hoefler and Snir 2011] T. Hoefler and M. Snir, "Generic topology mapping
  strategies for large-scale parallel architectures," in *Proceedings of ICS
  '11*, 75–84, ACM, 2011.  The greedy placement and pairwise-swap refinement
  `--topology` performs.
- [Koopmans and Beckmann 1957] T. C. Koopmans and M. Beckmann, "Assignment
  problems and the location of economic activities," *Econometrica* 25(1),
  53–76, 1957.  The quadratic assignment problem `--topology` approximates.

### Implementation

- [MPI Forum 2023] Message Passing Interface Forum, *MPI: A Message-Passing
  Interface Standard, Version 4.1*, 2023.
- [Steele et al. 2014] G. L. Steele Jr., D. Lea and C. H. Flood, "Fast
  splittable pseudorandom number generators," in *Proceedings of OOPSLA 2014*,
  453–472, ACM, 2014.  SplitMix64, the generator in `src/Ume/random.hh`.
- [Durstenfeld 1964] R. Durstenfeld, "Algorithm 235: Random permutation,"
  *Communications of the ACM* 7(7), 420, 1964.  The in-place Fisher-Yates
  shuffle `random` uses.
- [Trott et al. 2022] C. R. Trott et al., "Kokkos 3: Programming model
  extensions for the exascale era," *IEEE Transactions on Parallel and
  Distributed Systems* 33(4), 805–817, 2022.
- [Goldberg 1991] D. Goldberg, "What every computer scientist should know
  about floating-point arithmetic," *ACM Computing Surveys* 23(1), 5–48, 1991.
  Why a change in summation order changes the answer.
