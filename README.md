# Zeitgeist

A two-dimensional n-body simulation. The bodies are Gaussians and the nodes of a complete graph. The weight of an edge is the time since that pair last collided, and the mass of each Gaussian is its PageRank.

```
mᵢ = PageRank(W)ᵢ
Wᵢⱼ = t − tᵢⱼ
```

`tᵢⱼ` is the time of the most recent collision between Gaussians `i` and `j`. It starts at zero, so before any collision the weight is the age of the run. A collision sets it to the current time and that weight drops to zero. PageRank uses damping 0.85. The resulting rank is the gravitational and inertial mass. The standard deviation is proportional to mass. The density still integrates to that mass, so a heavier Gaussian is wider and lower. Changing mass does not rescale velocity.

For each Gaussian, every other Gaussian is evaluated at its center. The Gaussian itself is sampled with a random number generator: a draw from a 2D isotropic Gaussian is uniformly distributed in height from zero up to the peak. If the other value falls under that sample, and out of the far tail, the pair collides. The impulse is proportional to the sample. An overlap potential keeps two centers from sitting on the same point, where that test goes quiet.

Heavier Gaussians pull harder and spread wider. A long-quiet pair keeps a heavy edge, which feeds rank toward its endpoints. A collision spends that history.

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

The sliders set the body count, gravity, PageRank damping, and time scale. Reset keeps the current slider values and draws a new placement.

Brighter edges are pairs that have gone longer without colliding. Blue Gaussians are light and gold Gaussians are heavy, relative to the mean mass.

## Test

```
go test
```
