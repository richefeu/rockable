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
| `contactAnisotropy a` | 0 | in [-1, 2], see below |
| `axis x y z` | 0 0 1 | direction *d* of the two anisotropies |
| `orientation k` | 0 | the longest axes *u* are drawn with the density exp(*k* (*u.d*)²): *k* > 0 along *d*, *k* < 0 normal to it |
| `connected 0/1` | 1 | start from a spanning tree, to get a single cluster (if `coordination` ≥ 2) |
| `tolerance`, `margin`, `reach` | 1e-5, 1e-3, 0.6 | lengths relative to the mean Rmax: error on the contacts, smallest gap of the pairs that must not touch, largest gap to be closed (increased if needed) |
| `rounds n` | 60 | maximum number of selection/closure rounds |
| `seed n` | 12345 | a seed gives the same packing for any number of threads |

Two of `nbGrains`, `solidFraction` and the cell are enough. When `nbGrains` and the cell are both given, `solidFraction` is
ignored.

`a` is defined by the density of the contact normals, E(n) = (1 + a P₂(n·d)) / 4π, and measured by a = 5 ⟨P₂(n·d)⟩.
There is one normal per touching pair, that of its smallest distance.

## Method

1. The grains are placed at random with a reduced size, then they grow while they are relaxed (FIRE).
2. Some of the close pairs are selected: a spanning tree, then the smallest gaps with quotas on |n·d|.
3. Their gaps are closed (FIRE, then Levenberg-Marquardt), the other pairs being kept apart. The pull is bounded (Huber), so
   that a contact that cannot be closed does not disturb the others; it is released and replaced.
4. The normals rotate meanwhile, so the pairs in excess are replaced until the anisotropy is right.

The distances have the same definition as in `Interaction.cpp`, with -tol ≤ dn ≤ 0 for each touching pair.

## Limits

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

## Neural network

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
not better than assuming that the targets are met. Therefore `shapepack` does not use it: the loop on the rounds measures and
corrects the anisotropy directly.
