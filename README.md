# Zeitgeist

Gaussians in a triangulation. The weight of a link is the time since that pair last collided, and the mass of each Gaussian is its PageRank. Positions follow those weights: a long-quiet link is a long distance, a just-collided link stays the short edge, and the drawing is the Delaunay mesh of that placement.

```
mᵢ = PageRank(W)ᵢ
Wᵢⱼ = t − tᵢⱼ
lengthᵢⱼ = a + b Wᵢⱼ
```

`tᵢⱼ` is the time of the most recent collision between Gaussians `i` and `j`. It starts at zero, so before any collision the weight is the age of the run. A collision spends part of that age and keeps the rest, and the same pair does not collide again until the encounter has passed. PageRank uses damping 0.85. The resulting rank is the mass. The standard deviation is proportional to mass. The density still integrates to that mass, so a heavier Gaussian is wider and lower. Changing mass does not rescale velocity.

The space is the Delaunay mesh. Each edge relaxes toward a length that grows with the age of that link and then levels off: a long-quiet edge is long, a just-collided edge is shorter, and pairs that are not on the mesh are left alone. Tension is how quickly the bodies move there.

For each Gaussian, every other Gaussian is evaluated at its center. The Gaussian itself is sampled with a random number generator: a draw from a 2D isotropic Gaussian is uniformly distributed in height from zero up to the peak. If the other value clears that draw, and sits out of the far tail, the pair collides. A closer pair is taller at the center, so it clears the draw more often. The kick is proportional to the sample. It shoves the two bodies off the mesh, then fades, and the edge shortens.

A long-quiet pair keeps a heavy edge, which feeds rank toward its endpoints and stretches the mesh. A collision spends that history.

## Run

```
go run .
```

This serves the simulation at http://127.0.0.1:8080 and opens a browser. The page is embedded in the binary, so `go build` produces a single executable.

```
go run . -addr 127.0.0.1:9090 -open=false -seed 1
```

| Flag | Default | Meaning |
| --- | --- | --- |
| `-addr` | `127.0.0.1:8080` | Listen address |
| `-open` | `true` | Open a browser window |
| `-seed` | `0` | Placement seed. `0` uses the current time |

## Controls

Drag inside the ring to attract. Shift-drag, or right-drag, to repel. Click a Gaussian to read its mass and its oldest and newest edges.

| Key | Action |
| --- | --- |
| Space | Pause |
| R | Reset |
| E | Show or hide edges |
| T | Show or hide trails |
| Esc | Clear the selection |

The sliders set the body count, tension, PageRank damping, and time scale. Reset keeps the current slider values and draws a new placement.

The mesh is the triangulation. Brighter edges have gone longer without colliding. Blue Gaussians are light and gold Gaussians are heavy, relative to the mean mass.

## Test

```
go test
```
