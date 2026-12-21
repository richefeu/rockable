# shapepack

Assembles R-shapes (convex or concave) in a box or in a periodic cell, so that they **touch geometrically**, with a
given solid fraction, number of neighbours and anisotropy. There is no mechanics: the packing has contacts, but it is not
in equilibrium. It is a starting point for `rockable`.

```
shapepack input.txt [keyword=value ...] [-o prefix]
cd example && shapepack input.txt solidFraction=0.45 -o dense && see dense.conf
```

It writes `prefix.conf` (its mechanical parameters are placeholders, **to be set** before a computation), `prefix.shp`,
`prefix_contacts.txt` and `prefix_report.txt`. The exit code is 0 for an admissible packing, 2 otherwise (grains too large
for the cell, overlaps), 1 for a wrong input. An admissible packing may still miss some targets: read the report.

## Keywords

| keyword | default | meaning |
|---|---|---|
| `shapeFile file` | | library of shapes |
| `shape name p` | all the shapes | shape to be used, and its proportion in number (one line per shape) |
| `homothety min max` | 1 1 | uniform distribution of the homothety |
| `periodic 0/1` | 1 | periodic cell, or box with six walls |
| `nbGrains n` | | |
| `solidFraction phi` | 0.4 | |
| `boxSize Lx Ly Lz` or `h` (9 values) | | the cell, sheared if needed for `h` (each column is a side) |
| `boxRatio rx ry rz` | 1 1 1 | proportions of the cell when its size is not given |
| `coordination z` | 4 | mean number of touching neighbours (0: nothing is imposed) |
| `contactAnisotropy a` | 0 | in [-1, 2], see below; `free`: no quota, *a* is measured and not imposed |
| `axis x y z` | 0 0 1 | direction *d* of the contact anisotropy |
| `orientationSpread sigma` | | in degrees: mean angle between the axes *u* of the grains and *e*, see below |
| `orientation k` | 0 | or the axes *u* are drawn with the density exp(*k* (*u.e*)²): *k* > 0 along *e*, *k* < 0 normal to it |
| `orientationAxis x y z` | *d* | direction *e* of the orientation of the grains |
| `shapeAxis long/middle/short` | long | the axis *u* of each shape: principal axis of inertia with the smallest, middle or largest moment |
| `orientationLock 0/1` | 1 | when an orientation is imposed, the grains only turn around *u*, so that the drawn orientations are kept |
| `connected 0/1` | 1 | start from a spanning tree, to get a single cluster (if `coordination` ≥ 2) |
| `tolerance`, `margin`, `reach` | 1e-5, 1e-3, 0.6 | lengths relative to the mean Rmax: error on the contacts, smallest gap of the pairs that must not touch, largest gap to be closed (increased if needed) |
| `rounds n` | 60 | maximum number of selection/closure rounds |
| `seed n` | 12345 | a seed gives the same packing for any number of threads |
| `learning none/logistic/network` | none | foresees the gaps that cannot be closed, see below |
| `learnGrains n`, `learnPackings n` | 200, 60 | size and number of the small packings used to learn |

Two of `nbGrains`, `solidFraction` and the cell are enough. When `nbGrains` and the cell are both given, `solidFraction` is
ignored.

`a` is defined by the density of the contact normals, E(n) = (1 + a P₂(n·d)) / 4π, and measured by a = 5 ⟨P₂(n·d)⟩.
There is one normal per touching pair, that of its smallest distance. With `contactAnisotropy free`, the pairs are selected
by their gap only, and *a* is what the packing gives (it may then be outside [-1, 2]: a = 5 ⟨P₂⟩ lies in [-2.5, 5]).

## Orientation of the grains

The shapes are written in their principal frame (`I/m` gives the three moments, computed if missing), and `shapeAxis`
picks one of the principal axes, *u*. It must be unique: an axis whose moment equals another one within 1 % (all the axes
of a cube or of a sphere, the long axis of a disc) does not define a direction, and the orientation of this shape is left
at random, with a warning.

`orientationSpread sigma` draws *u* with the Watson density exp(*k* (*u.e*)²), *k* being chosen so that the mean angle
⟨θ⟩ = σ, with θ the angle between the axis *u* and *e* (θ ≤ 90°). For a small σ, the tilt is Gaussian (θ follows a
Rayleigh law) and k ≈ π/(4σ²). `sigma 0` aligns all the axes; σ tends to 57.3° (1 rad) for random orientations, which
is the upper bound. The rotation around *u* is random.

The report gives the measured `orientationSpread` (same definition, in degrees) and `nematicOrder` ⟨P₂(*u.e*)⟩, before
(`...Init`) and after the closure of the gaps; the shapes whose axis is not unique are left out.

By default the orientations are locked: a grain may only turn around its axis *u*, so the measured spread is exactly
the drawn one. This removes degrees of freedom, and the coordination that can be reached is lower: z ≤ 2f with f = 3
for an axisymmetric shape (capsule), f = 4 otherwise. With `orientationLock 0`, the grains turn freely while they grow
and touch; the orientations then drift (aligned capsules at phi = 0.5 end with σ ≈ 20°).

The orientation of the grains and the anisotropy of the contacts are coupled: aligned capsules touch by their sides, and
imposing isotropic normals on them is slow and may fail, whereas `contactAnisotropy free` gives a ≈ -1. On 1000 capsules
(aspect ratio 2, phi = 0.5, z = 4, aligned): about 10 s with a = 0 imposed, 0.4 s with `free`.

## Method

1. The grains are placed at random with a reduced size, then they grow while they are relaxed (FIRE).
2. Some of the close pairs are selected: a spanning tree, then the smallest gaps with quotas on |n·d|.
3. Their gaps are closed (FIRE, then Levenberg-Marquardt), the other pairs being kept apart. The pull is bounded (Huber), so
   that a contact that cannot be closed does not disturb the others; it is released and replaced.
4. The normals rotate meanwhile, so the pairs in excess are replaced until the anisotropy is right.

The distances have the same definition as in `Interaction.cpp`, with -tol ≤ dn ≤ 0 for each touching pair.

## Limits

- A locked orientation can prevent the growth in dense packings (capsules at phi = 0.62 with σ = 15°): the report then
  says `admissible 0`.
- The targets are not independent. If they are not compatible, the best state found is kept (for instance, contacts along
  the direction of aligned capsules).
- The periodic cell must be wider than 4 Rmax, as `rockable` considers a single image of each neighbour.
- The walls do not count in the coordination, and no contact with them is sought: a small gap is left.
- The growth is slow for a small Minkowski radius and for dense packings of angular grains.
- `rockable` ignores an edge-edge contact if |Ei|² |Ej|² sin² < 1e-12. For nearly parallel edges, this is what is wanted:
  the contact is held by vertex-edge contacts. But the value is absolute, so it also concerns crossed edges when they are
  short (1 mm or less, in metres), and no other contact replaces them. shapepack prints a warning; use a larger unit of
  length.

On 10 cores (Apple silicon, z = 5):

| grains | shape | phi | time | memory |
|---|---|---|---|---|
| 300 000 | cubes | 0.5 | 4.7 min | 4.6 GB |
| 300 000 | concave L | 0.4 | 6.7 min | 5.5 GB |

## Local learning (`learning network` or `learning logistic`)

A few gaps that cannot be closed are enough to break the whole network of contacts at each round, and this happens more
often as the packing gets larger. With `learning`, shapepack first makes `learnPackings` small periodic packings of
`learnGrains` grains, with the same shapes and targets, and learns from each selected pair whether its gap could be closed.
Each pair is described by 17 local quantities (its gap, and the surroundings of its two grains), so what is learnt on
small packings holds on large ones. In the large packing, the pairs whose probability of staying open is above a threshold
are replaced before anything moves. The threshold is chosen on 6 packings of 5 `learnGrains` grains, among 0.02 to 0.4
and "no model": the model is dropped if it does not help, and it is not even tried when more than 10 % of the gaps stay open
(the contacts are then no longer independent).

`network` is the network of toofus (17-24-2, tanh, softmax and cross-entropy), `logistic` the same without hidden layer.
The cost (a few seconds to a minute) does not depend on the number of grains. 10 threads, spheres, phi = 0.55, z = 5:

| grains | without: time, z | network: time, z |
|---|---|---|
| 10 000 | 78 s, 4.976 | 13 s, 5 |
| 100 000 | 315 s, 4.976 | 58 s, 4.999 |
| 100 000, phi = 0.60 | 530 s, 4.820 | 101 s, 5 |

It does not help when nearly all the gaps can be closed, nor near the limit z = 2f (f = 6, 5 for capsules, 3 for spheres),
where the learning is paid for nothing. The logistic regression did as well as the network in all the cases tested.
`shapepack_study contacts` measures how well the model learnt on small packings ranks the pairs of a large one.

## Neural network that foresees a whole packing

`shapepack_study` makes many small packings with random targets, then tries to predict what is obtained. The network of
toofus (`DeepNeuralNetwork.hpp`) is compared with simpler models. Mean
absolute errors for 1100 packings of 200 grains, 11 shapes, targets often too ambitious on purpose:

| model | z, known shapes | a, known shapes | z, new shape | a, new shape |
|---|---|---|---|---|
| what is asked is obtained | 0.52 | 0.30 | **0.52** | 0.30 |
| linear regression | 0.69 | 0.29 | 0.88 | **0.29** |
| quadratic regression | 0.58 | 0.23 | 1.80 | 0.47 |
| network (8-16-16-3) | **0.38** | **0.20** | 0.82 | 0.34 |

For shapes that belong to the campaign, the network tells better than the others what can be reached. For a new shape, it is
not better than assuming that the targets are met. Therefore `shapepack` does not use this network, but the local one above.
