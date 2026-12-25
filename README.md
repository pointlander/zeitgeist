# Zeitgeist

A two-dimensional n-body simulation. The circles are the nodes of a complete graph. The weight of an edge is the time since that pair last collided, and the mass of each circle is its PageRank.

```
mᵢ = PageRank(W)ᵢ
Wᵢⱼ = t − tᵢⱼ
```

`tᵢⱼ` is the time of the most recent collision between circles `i` and `j`. It starts at zero, so before any collision the weight is the age of the run. A collision sets it to the current time and that weight drops to zero. PageRank uses damping 0.85. The resulting rank is the gravitational and inertial mass. Radius scales with the square root of mass, so area tracks mass. Changing mass does not rescale velocity.

Heavier circles pull harder and are larger targets. A long-quiet pair keeps a heavy edge, which feeds rank toward its endpoints. A collision spends that history.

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

Drag inside the ring to attract. Shift-drag, or right-drag, to repel. Click a circle to read its mass and its oldest and newest edges.

| Key | Action |
| --- | --- |
| Space | Pause |
| R | Reset |
| E | Show or hide edges |
| T | Show or hide trails |
| Esc | Clear the selection |

The sliders set the body count, gravity, PageRank damping, and time scale. Reset keeps the current slider values and draws a new placement.

Brighter edges are pairs that have gone longer without colliding. Blue circles are light and gold circles are heavy, relative to the mean mass.

## Test

```
go test
```
