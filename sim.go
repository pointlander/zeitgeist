// Copyright 2026 The Zeitgeist Authors. All rights reserved.
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

package main

import (
	"math"
	"math/rand/v2"
)

const (
	substepDt    = 1.0 / 240
	maxSpeed     = 8.0
	pageRankTol  = 1e-12
	pageRankIter = 200
	// gaussianTail is the smallest fraction of a peak that still counts as a
	// collision. A Gaussian is positive everywhere; below this the sample is
	// a numerical tail and does not stamp the graph.
	gaussianTail = 1e-3
	// embedRate is how fast a body closes on its place in the mesh, per
	// second, when tension equals meshG0. embedDamp is how fast velocity
	// that is not that chase fades, per second.
	embedRate = 2.4
	embedDamp = 3.2
	meshG0    = 0.055
	// ageKeep is the fraction of a link's age that survives a collision.
	// The rest is spent. encounterGap is the quiet time before that same
	// pair can collide again, so one overlap is one encounter.
	ageKeep      = 0.55
	encounterGap = 0.45
	// coastTime is how long a body keeps the collision shove before the mesh
	// pulls it back. edgeHold is how long an edge stays in the mesh after it
	// leaves the Delaunay triangulation, so a quiet link can stretch.
	coastTime = 0.45
	edgeHold  = 3.5
	// coastSpeed is the fastest shove, in world units per second.
	coastSpeed = 1.5
)

// Sim places Gaussians by a triangulation of the time-link weights.
//
// Each body is an isotropic Gaussian and a node of a complete undirected
// graph. The weight of an edge is the time since that pair last collided.
// Those weights start at zero (Last is the epoch). A collision spends part
// of the age and keeps the rest, and the same pair waits out an encounter
// before it can collide again. PageRank on the mesh, not on every pair, is
// each body's mass. The standard deviation is proportional to mass. The
// density still integrates to that mass, so a heavier body is wider and its
// peak is lower. Changing mass does not rescale velocity.
//
// The plane is not a free Newtonian space. The mesh is the space. Each edge
// relaxes toward a length that keeps growing with that link's age. An edge
// that drops out of the Delaunay triangulation is held for a few seconds so
// a quiet link can stretch. Tension is how quickly the bodies move there,
// after a collision has let them coast.
//
// A collision is a sample test. For a given Gaussian, every other Gaussian
// is evaluated at that center. The given Gaussian is sampled with the random
// number generator: a point drawn from a 2D isotropic Gaussian lands at a
// height uniformly distributed from 0 to the peak, so the sample is peak
// times a uniform draw. If the other Gaussian's value clears that draw and
// sits above the tail floor, the pair collides. A closer pair is taller at
// the center, so it clears the draw more often. The shove is that overlap,
// as a fraction of the peak, applied as a velocity along the line of
// centers. The bodies coast, and then the mesh pulls them back.
type Sim struct {
	Bodies      []Body
	Last        []float64 // Last[i*n+j] so that Time-Last is the link's age
	Touch       []float64 // Touch[i*n+j] is the time of the latest encounter
	Tris        [][3]int  // Delaunay triangulation of the current positions
	Links       [][2]int  // mesh edges, including ones held after they leave the triangulation
	Time        float64
	G           float64 // tension: how fast bodies chase the mesh
	pose        int     // kept for the alignment helper used by tests
	goalX       []float64
	goalY       []float64
	coast       []float64 // coast[i] is the time until which body i ignores the mesh chase
	held        []float64 // held[i*n+j] is when that edge was last in the triangulation
	haveGoal    bool
	gap         float64 // minimum center distance of the mesh
	Soft        float64
	Restitution float64
	Damping     float64 // PageRank damping factor
	WorldR      float64
	BaseR       float64 // Gaussian sigma at mean mass
	Speed       float64
	Paused      bool
	Collisions  int
	Seed        int64
	rng         *rand.Rand

	Pointer struct {
		Active bool
		X, Y   float64
		Mode   float64 // +1 attract, -1 repel
	}
}

// Body is one Gaussian. R is the standard deviation.
type Body struct {
	X, Y   float64
	VX, VY float64
	Mass   float64
	R      float64
	// Strength is the weighted degree: the sum of incident edge weights.
	Strength float64
}

// Sigma is the standard deviation of a Gaussian with this mass.
// It is proportional to mass. BaseR is the width at the mean mass.
func (s *Sim) Sigma(mass float64) float64 {
	n := len(s.Bodies)
	if n == 0 || s.BaseR <= 0 {
		return 0
	}
	mean := 1 / float64(n)
	r := s.BaseR
	if mass > 0 && mean > 0 {
		r = s.BaseR * mass / mean
	}
	minR := s.BaseR * 0.42
	maxR := s.BaseR * 3.4
	if maxR > s.WorldR*0.28 {
		maxR = s.WorldR * 0.28
	}
	if r < minR {
		r = minR
	}
	if r > maxR {
		r = maxR
	}
	return r
}

// Peak is the value of the mass-normalized Gaussian at its center.
// The blob integrates to Mass.
func (b Body) Peak() float64 {
	s2 := b.R * b.R
	if s2 < 1e-18 {
		s2 = 1e-18
	}
	if b.Mass <= 0 {
		return 0
	}
	return b.Mass / (2 * math.Pi * s2)
}

// Eval is the Gaussian at a world point.
func (b Body) Eval(x, y float64) float64 {
	s2 := b.R * b.R
	if s2 < 1e-18 || b.Mass <= 0 {
		return 0
	}
	dx := x - b.X
	dy := y - b.Y
	return b.Peak() * math.Exp(-(dx*dx+dy*dy)/(2*s2))
}

// gaussianHit reports whether other, evaluated at the center of given, clears
// a uniform sample of given. selfU is in [0, 1). A taller overlap clears the
// draw more often, so a closer pair collides more often. proportion is that
// overlap divided by the given peak, which is how hard the collision pushes.
func gaussianHit(given, other Body, selfU float64) (hit bool, proportion float64) {
	peak := given.Peak()
	if peak <= 0 || other.Mass <= 0 || other.R <= 0 {
		return false, 0
	}
	sample := other.Eval(given.X, given.Y)
	self := peak * selfU
	if sample < gaussianTail*peak || sample <= self {
		return false, 0
	}
	return true, sample / peak
}

// NewSim builds a spinning disk of n equal-mass Gaussians.
func NewSim(n int, seed int64) *Sim {
	if n < 2 {
		n = 2
	}
	if n > 56 {
		n = 56
	}
	touch := make([]float64, n*n)
	for i := range touch {
		touch[i] = -1e9
	}
	held := make([]float64, n*n)
	for i := range held {
		held[i] = -1
	}
	s := &Sim{
		Bodies:      make([]Body, n),
		Last:        make([]float64, n*n),
		Touch:       touch,
		coast:       make([]float64, n),
		held:        held,
		G:           0.055,
		Soft:        0.05,
		Restitution: 0.992,
		Damping:     0.85,
		WorldR:      1,
		BaseR:       0.36 / math.Sqrt(float64(n)),
		Speed:       1,
		Seed:        seed,
		rng:         rand.New(rand.NewPCG(uint64(seed), uint64(seed)^0x9e3779b97f4a7c15)),
	}
	s.place()
	s.updateMasses()
	s.resolveWalls()
	s.layoutMesh()
	return s
}

func (s *Sim) place() {
	n := len(s.Bodies)
	r := s.BaseR
	mass := 1 / float64(n)
	limit := s.WorldR - r*1.35
	if limit < s.WorldR*0.3 {
		limit = s.WorldR * 0.3
	}
	for i := 0; i < n; i++ {
		x, y := 0.0, 0.0
		placed := false
		for relax := 0; relax < 8 && !placed; relax++ {
			need := r * 2.2 * (1 - 0.1*float64(relax))
			for attempt := 0; attempt < 240; attempt++ {
				ang := s.rng.Float64() * 2 * math.Pi
				rad := math.Sqrt(s.rng.Float64()) * limit
				x = math.Cos(ang) * rad
				y = math.Sin(ang) * rad
				ok := true
				need2 := need * need
				for j := 0; j < i; j++ {
					dx := x - s.Bodies[j].X
					dy := y - s.Bodies[j].Y
					if dx*dx+dy*dy < need2 {
						ok = false
						break
					}
				}
				if ok {
					placed = true
					break
				}
			}
		}
		if !placed {
			ang := 2 * math.Pi * float64(i) / float64(n)
			rad := limit * 0.72
			x = math.Cos(ang) * rad
			y = math.Sin(ang) * rad
		}
		rr := math.Hypot(x, y)
		const omega = 0.42
		tx, ty := 0.0, 0.0
		if rr > 1e-8 {
			tx, ty = -y/rr, x/rr
		}
		speed := omega * rr
		s.Bodies[i] = Body{
			X:    x,
			Y:    y,
			VX:   tx*speed + (s.rng.Float64()-0.5)*0.05,
			VY:   ty*speed + (s.rng.Float64()-0.5)*0.05,
			Mass: mass,
			R:    r,
		}
	}
}

// Step advances the triangulation for dt seconds, then sets every mass from PageRank.
func (s *Sim) Step(dt float64) {
	if dt > 0 {
		left := dt
		since := 1.0 / 60
		for left > 1e-12 {
			h := substepDt
			if h > left {
				h = left
			}
			if s.G > 0 && since >= 1.0/60-1e-12 {
				s.refreshGoal()
				since = 0
			}
			s.substep(h)
			since += h
			left -= h
		}
	}
	s.updateMasses()
	s.resolveWalls()
	s.layoutMesh()
}

func (s *Sim) substep(dt float64) {
	n := len(s.Bodies)
	ax := make([]float64, n)
	ay := make([]float64, n)

	if s.Pointer.Active && s.Pointer.Mode != 0 {
		for i := range s.Bodies {
			dx := s.Pointer.X - s.Bodies[i].X
			dy := s.Pointer.Y - s.Bodies[i].Y
			dist := math.Hypot(dx, dy)
			if dist < 1e-8 {
				continue
			}
			mag := 0.9 / (dist + 0.08)
			if mag > 3 {
				mag = 3
			}
			mag *= s.Pointer.Mode
			ax[i] += mag * dx / dist
			ay[i] += mag * dy / dist
		}
	}

	s.chase(dt)

	for i := range s.Bodies {
		s.Bodies[i].VX += ax[i] * dt
		s.Bodies[i].VY += ay[i] * dt
		s.Bodies[i].X += s.Bodies[i].VX * dt
		s.Bodies[i].Y += s.Bodies[i].VY * dt
		sp := math.Hypot(s.Bodies[i].VX, s.Bodies[i].VY)
		if sp > maxSpeed {
			scale := maxSpeed / sp
			s.Bodies[i].VX *= scale
			s.Bodies[i].VY *= scale
		}
	}
	s.Time += dt
	s.resolveContacts(true)
	s.resolveWalls()
	s.enforceGap()
	s.resolveWalls()
}

// enforceGap keeps centers from sitting inside one Gaussian. The embedding
// asks for this gap; collision kicks are not allowed to close it.
func (s *Sim) enforceGap() {
	if !s.haveGoal || s.gap <= 0 {
		return
	}
	n := len(s.Bodies)
	gap := s.gap
	for sweep := 0; sweep < 4; sweep++ {
		for i := 0; i < n; i++ {
			bi := &s.Bodies[i]
			for j := i + 1; j < n; j++ {
				bj := &s.Bodies[j]
				dx := bj.X - bi.X
				dy := bj.Y - bi.Y
				dist := math.Hypot(dx, dy)
				if dist >= gap {
					continue
				}
				if dist < 1e-8 {
					dx, dy = 1, 0
					dist = 1e-8
				}
				nx, ny := dx/dist, dy/dist
				push := (gap - dist) / 2
				bi.X -= nx * push
				bi.Y -= ny * push
				bj.X += nx * push
				bj.Y += ny * push
				rel := (bi.VX-bj.VX)*nx + (bi.VY-bj.VY)*ny
				if rel > 0 {
					bi.VX -= rel * 0.5 * nx
					bi.VY -= rel * 0.5 * ny
					bj.VX += rel * 0.5 * nx
					bj.VY += rel * 0.5 * ny
				}
			}
		}
	}
}

// refreshGoal relaxes the Delaunay mesh in place. Each edge's rest length
// grows with that link's age, and the mean rest is scaled to the mean
// current edge so the cloud keeps its size. G == 0 does not call this.
func (s *Sim) refreshGoal() {
	n := len(s.Bodies)
	s.haveGoal = false
	if n < 2 || s.G == 0 {
		return
	}
	xs := make([]float64, n)
	ys := make([]float64, n)
	for i, b := range s.Bodies {
		xs[i] = b.X
		ys[i] = b.Y
	}
	minSep := 2.05 * s.BaseR
	pack := s.WorldR * 0.78 / math.Sqrt(float64(n))
	if minSep > pack {
		minSep = pack
	}
	// One edge set for the whole relaxation. Rebuilding the triangulation
	// on the moving points would drop a long edge before it can stretch.
	edges := s.physicsEdges(xs, ys)
	const iters = 10
	const beta = 0.4
	for iter := 0; iter < iters && len(edges) > 0; iter++ {
		meanDist := 0.0
		meanRest := 0.0
		dists := make([]float64, len(edges))
		rests := make([]float64, len(edges))
		for k, e := range edges {
			dx := xs[e[1]] - xs[e[0]]
			dy := ys[e[1]] - ys[e[0]]
			dists[k] = math.Hypot(dx, dy)
			rests[k] = linkLength(s.EdgeWeight(e[0], e[1]))
			meanDist += dists[k]
			meanRest += rests[k]
		}
		nf := float64(len(edges))
		meanDist /= nf
		meanRest /= nf
		fit := 1.0
		if meanRest > 1e-8 {
			fit = meanDist / meanRest
		}
		for k, e := range edges {
			rest := rests[k] * fit
			if rest < minSep {
				rest = minSep
			}
			if rest > s.WorldR*0.85 {
				rest = s.WorldR * 0.85
			}
			i, j := e[0], e[1]
			dx := xs[j] - xs[i]
			dy := ys[j] - ys[i]
			dist := dists[k]
			if dist < 1e-8 {
				dx, dy, dist = 1e-4, 0, 1e-4
			}
			nx, ny := dx/dist, dy/dist
			shift := beta * (dist - rest) / 2
			xs[i] += nx * shift
			ys[i] += ny * shift
			xs[j] -= nx * shift
			ys[j] -= ny * shift
		}
	}
	spread(xs, ys, minSep)
	contain(xs, ys, s.WorldR*0.86)
	s.gap = minSep
	s.goalX = xs
	s.goalY = ys
	s.haveGoal = true
}

// chase moves each body toward its place on the mesh. A body that is still
// coasting keeps the collision velocity, with a little drag, and the mesh
// waits.
func (s *Sim) chase(dt float64) {
	if dt <= 0 || !s.haveGoal || s.G == 0 {
		return
	}
	scale := s.G / meshG0
	rate := embedRate * scale
	if rate > 14 {
		rate = 14
	}
	decay := math.Exp(-embedDamp * scale * dt)
	drag := math.Exp(-0.5 * dt)
	const cap = 1.35
	for i := range s.Bodies {
		b := &s.Bodies[i]
		if i < len(s.coast) && s.Time < s.coast[i] {
			b.VX *= drag
			b.VY *= drag
			continue
		}
		vx := rate * (s.goalX[i] - b.X)
		vy := rate * (s.goalY[i] - b.Y)
		sp := math.Hypot(vx, vy)
		if sp > cap {
			vx *= cap / sp
			vy *= cap / sp
		}
		b.VX = vx + (b.VX-vx)*decay
		b.VY = vy + (b.VY-vy)*decay
	}
}

// layoutMesh stores the Delaunay triangulation of the current positions.
func (s *Sim) layoutMesh() {
	n := len(s.Bodies)
	xs := make([]float64, n)
	ys := make([]float64, n)
	for i, b := range s.Bodies {
		xs[i] = b.X
		ys[i] = b.Y
	}
	s.Tris = delaunay(xs, ys)
	s.Links = s.physicsEdges(xs, ys)
}

// physicsEdges is the Delaunay mesh plus any edge that left it within
// edgeHold. Fresh edges are stamped at the current time. The returned set
// is what the relaxation, the drawing, and PageRank share.
func (s *Sim) physicsEdges(xs, ys []float64) [][2]int {
	n := len(xs)
	if n < 2 || len(ys) != n {
		return nil
	}
	if len(s.held) != n*n {
		s.held = make([]float64, n*n)
		for i := range s.held {
			s.held[i] = -1
		}
	}
	fresh := meshEdges(n, delaunay(xs, ys))
	seen := make([]bool, n*n)
	for _, e := range fresh {
		a, b := e[0], e[1]
		if a > b {
			a, b = b, a
		}
		s.held[a*n+b] = s.Time
		s.held[b*n+a] = s.Time
		seen[a*n+b] = true
	}
	out := make([][2]int, 0, len(fresh)+8)
	out = append(out, fresh...)
	for a := 0; a < n; a++ {
		for b := a + 1; b < n; b++ {
			if seen[a*n+b] {
				continue
			}
			when := s.held[a*n+b]
			if when >= 0 && s.Time-when <= edgeHold {
				out = append(out, [2]int{a, b})
			}
		}
	}
	return out
}

// resolveContacts samples every Gaussian against the others. A hit spends
// part of that link's age once per encounter and shoves the pair apart.
// They coast for coastTime before the mesh chase takes the velocity back.
func (s *Sim) resolveContacts(stamp bool) {
	if !stamp || s.rng == nil {
		return
	}
	n := len(s.Bodies)
	selfU := make([]float64, n)
	for i := range selfU {
		selfU[i] = s.rng.Float64()
	}
	for i := 0; i < n; i++ {
		bi := &s.Bodies[i]
		for j := i + 1; j < n; j++ {
			bj := &s.Bodies[j]
			hitI, propI := gaussianHit(*bi, *bj, selfU[i])
			hitJ, propJ := gaussianHit(*bj, *bi, selfU[j])
			if !hitI && !hitJ {
				continue
			}
			idx := i*n + j
			jdx := j*n + i
			if s.Time-s.Touch[idx] < encounterGap {
				continue
			}
			prop := propI
			if propJ > prop {
				prop = propJ
			}
			dx := bj.X - bi.X
			dy := bj.Y - bi.Y
			dist := math.Hypot(dx, dy)
			if dist < 1e-8 {
				continue
			}
			nx, ny := dx/dist, dy/dist
			// The mesh chase keeps approach speeds tiny, so the shove is the
			// overlap itself, as a separating velocity.
			shove := prop * coastSpeed
			bi.VX -= nx * shove
			bi.VY -= ny * shove
			bj.VX += nx * shove
			bj.VY += ny * shove
			capSpeed(bi, coastSpeed)
			capSpeed(bj, coastSpeed)
			if len(s.coast) == n {
				until := s.Time + coastTime
				if s.coast[i] < until {
					s.coast[i] = until
				}
				if s.coast[j] < until {
					s.coast[j] = until
				}
			}
			s.spendAge(i, j)
			s.Touch[idx] = s.Time
			s.Touch[jdx] = s.Time
			s.Collisions++
		}
	}
}

// spendAge keeps ageKeep of the link's age and spends the rest. The weight
// does not drop to zero, so a run of collisions shortens the link gradually.
func (s *Sim) spendAge(i, j int) {
	n := len(s.Bodies)
	idx := i*n + j
	jdx := j*n + i
	age := s.Time - s.Last[idx]
	if age < 0 {
		age = 0
	}
	kept := age * ageKeep
	s.Last[idx] = s.Time - kept
	s.Last[jdx] = s.Time - kept
}

func (s *Sim) resolveWalls() {
	e := s.Restitution
	for i := range s.Bodies {
		b := &s.Bodies[i]
		dist := math.Hypot(b.X, b.Y)
		// Keep the center one standard deviation inside the ring. The Gaussian
		// itself may fade across the line. A wider margin crushed heavy bodies
		// into the middle of the embedding.
		limit := s.WorldR - b.R
		if limit < s.WorldR*0.45 {
			limit = s.WorldR * 0.45
		}
		if dist <= limit || dist < 1e-12 {
			continue
		}
		nx, ny := b.X/dist, b.Y/dist
		b.X = nx * limit
		b.Y = ny * limit
		vn := b.VX*nx + b.VY*ny
		if vn > 0 {
			b.VX -= (1 + e) * vn * nx
			b.VY -= (1 + e) * vn * ny
		}
	}
}

func (s *Sim) updateMasses() {
	pr, strength := s.pageRank()
	for i := range s.Bodies {
		m := pr[i]
		if m < 1e-12 {
			m = 1e-12
		}
		s.Bodies[i].Mass = m
		s.Bodies[i].Strength = strength[i]
		s.Bodies[i].R = s.Sigma(m)
	}
}

// capSpeed limits a body's speed to limit.
func capSpeed(b *Body, limit float64) {
	sp := math.Hypot(b.VX, b.VY)
	if sp > limit && sp > 0 {
		b.VX *= limit / sp
		b.VY *= limit / sp
	}
}

// pageRank is weighted PageRank on the mesh: the Delaunay edges plus the
// edges still held after they left the triangulation. A pair that is not on
// that mesh does not carry the walk. The walk leaves j along edge j→i with
// probability proportional to the edge weight. A node whose incident weights
// are all zero is dangling and teleports uniformly. The returned vector
// sums to one.
func (s *Sim) pageRank() ([]float64, []float64) {
	n := len(s.Bodies)
	weights := make([]float64, n*n)
	strength := make([]float64, n)
	xs := make([]float64, n)
	ys := make([]float64, n)
	for i, b := range s.Bodies {
		xs[i] = b.X
		ys[i] = b.Y
	}
	for _, e := range s.physicsEdges(xs, ys) {
		i, j := e[0], e[1]
		age := s.Time - s.Last[i*n+j]
		if age <= 0 {
			continue
		}
		weights[i*n+j] = age
		weights[j*n+i] = age
		strength[i] += age
		strength[j] += age
	}

	pr := make([]float64, n)
	next := make([]float64, n)
	invN := 1 / float64(n)
	for i := range pr {
		pr[i] = invN
	}
	base := (1 - s.Damping) * invN
	d := s.Damping
	for iter := 0; iter < pageRankIter; iter++ {
		for i := range next {
			next[i] = base
		}
		for j := 0; j < n; j++ {
			pj := pr[j]
			if pj == 0 {
				continue
			}
			if strength[j] <= 0 {
				share := d * pj * invN
				for i := range next {
					next[i] += share
				}
				continue
			}
			scale := d * pj / strength[j]
			baseIdx := j * n
			for i := 0; i < n; i++ {
				wij := weights[baseIdx+i]
				if i == j || wij == 0 {
					continue
				}
				next[i] += scale * wij
			}
		}
		diff := 0.0
		for i := range next {
			diff += math.Abs(next[i] - pr[i])
			pr[i] = next[i]
		}
		if diff < pageRankTol {
			break
		}
	}
	sum := 0.0
	for _, v := range pr {
		sum += v
	}
	if sum > 0 {
		for i := range pr {
			pr[i] /= sum
		}
	}
	return pr, strength
}

// EdgeWeight is the time since bodies i and j last collided.
func (s *Sim) EdgeWeight(i, j int) float64 {
	if i == j {
		return 0
	}
	n := len(s.Bodies)
	age := s.Time - s.Last[i*n+j]
	if age < 0 {
		return 0
	}
	return age
}

// tri packs the upper triangle i < j into a flat index.
func tri(n, i, j int) int {
	if i > j {
		i, j = j, i
	}
	return i*(2*n-i-1)/2 + (j - i - 1)
}

type bodyFrame struct {
	X  float64 `json:"x"`
	Y  float64 `json:"y"`
	VX float64 `json:"vx"`
	VY float64 `json:"vy"`
	M  float64 `json:"m"`
	R  float64 `json:"r"`
	S  float64 `json:"s"`
}

type frame struct {
	T           float64     `json:"t"`
	Paused      bool        `json:"paused"`
	N           int         `json:"n"`
	Collisions  int         `json:"collisions"`
	G           float64     `json:"g"`
	Damping     float64     `json:"damping"`
	Restitution float64     `json:"e"`
	Speed       float64     `json:"speed"`
	WorldR      float64     `json:"worldR"`
	Seed        int64       `json:"seed"`
	KE          float64     `json:"ke"`
	Bodies      []bodyFrame `json:"bodies"`
	Last        []float64   `json:"last"`
	Tris        []int       `json:"tris"`
	Links       []int       `json:"links"`
}

func (s *Sim) frame() frame {
	n := len(s.Bodies)
	f := frame{
		T:           s.Time,
		Paused:      s.Paused,
		N:           n,
		Collisions:  s.Collisions,
		G:           s.G,
		Damping:     s.Damping,
		Restitution: s.Restitution,
		Speed:       s.Speed,
		WorldR:      s.WorldR,
		Seed:        s.Seed,
		Bodies:      make([]bodyFrame, n),
		Last:        make([]float64, n*(n-1)/2),
		Tris:        make([]int, 0, len(s.Tris)*3),
		Links:       make([]int, 0, len(s.Links)*2),
	}
	for _, t := range s.Tris {
		f.Tris = append(f.Tris, t[0], t[1], t[2])
	}
	for _, e := range s.Links {
		f.Links = append(f.Links, e[0], e[1])
	}
	for i, b := range s.Bodies {
		f.Bodies[i] = bodyFrame{X: b.X, Y: b.Y, VX: b.VX, VY: b.VY, M: b.Mass, R: b.R, S: b.Strength}
		f.KE += 0.5 * b.Mass * (b.VX*b.VX + b.VY*b.VY)
		for j := i + 1; j < n; j++ {
			f.Last[tri(n, i, j)] = s.Last[i*n+j]
		}
	}
	return f
}
