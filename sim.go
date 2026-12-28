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
	// coreA is the amplitude of the overlap potential
	// V = coreA * exp(-d² / (2(σᵢ²+σⱼ²))). A deep overlap rarely passes the
	// sample test (the other Gaussian is near its peak, which is not under a
	// uniform draw), so this potential is what keeps two centers from falling
	// into the same point.
	coreA = 0.004
)

// Sim is a two-dimensional n-body system whose masses are PageRank.
//
// Each body is an isotropic Gaussian. The bodies are the nodes of a complete
// undirected graph. The weight of the edge between two bodies is the time
// since they last collided. Those weights start at zero (Last is the epoch)
// and a collision sets Last to the current time, which drops that weight
// back to zero. PageRank on this weighted graph is each body's gravitational
// and inertial mass. The standard deviation is proportional to mass.
// The density still integrates to that mass, so a heavier body is wider
// and its peak is lower. Changing mass does not rescale velocity.
//
// A collision is a sample test. For a given Gaussian, every other Gaussian
// is evaluated at that center. The given Gaussian is sampled with the random
// number generator: a point drawn from a 2D isotropic Gaussian lands at a
// height uniformly distributed from 0 to the peak, so the sample is peak
// times a uniform draw. If the other Gaussian's value is under that sample
// and above the tail floor, the pair collides. The impulse is the elastic
// approach impulse scaled by that sample as a fraction of the given peak.
// An overlap potential keeps two centers from sitting on the same point,
// where that test goes quiet.
type Sim struct {
	Bodies      []Body
	Last        []float64 // Last[i*n+j] = time of the latest collision
	Time        float64
	G           float64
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

// gaussianHit reports whether other, evaluated at the center of given, falls
// under a uniform sample of given. selfU is in [0, 1). proportion is that
// sample divided by the given peak, which is how hard the collision pushes.
func gaussianHit(given, other Body, selfU float64) (hit bool, proportion float64) {
	peak := given.Peak()
	if peak <= 0 || other.Mass <= 0 || other.R <= 0 {
		return false, 0
	}
	sample := other.Eval(given.X, given.Y)
	self := peak * selfU
	if sample < gaussianTail*peak || sample >= self {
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
	s := &Sim{
		Bodies:      make([]Body, n),
		Last:        make([]float64, n*n),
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

// Step integrates the system for dt seconds, then sets every mass from PageRank.
func (s *Sim) Step(dt float64) {
	if dt <= 0 {
		s.updateMasses()
		return
	}
	left := dt
	for left > 1e-12 {
		h := substepDt
		if h > left {
			h = left
		}
		s.substep(h)
		left -= h
	}
	s.updateMasses()
	s.resolveWalls()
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

	soft2 := s.Soft * s.Soft
	for i := 0; i < n; i++ {
		bi := &s.Bodies[i]
		for j := i + 1; j < n; j++ {
			bj := &s.Bodies[j]
			dx := bj.X - bi.X
			dy := bj.Y - bi.Y
			dist2 := dx*dx + dy*dy
			dist := math.Sqrt(dist2)
			if dist < 1e-12 {
				continue
			}
			// Plummer softening: a_i += G m_j r_vec / (r^2 + ε^2)^(3/2).
			denom := dist2 + soft2
			inv := s.G / (denom * math.Sqrt(denom))
			ax[i] += inv * bj.Mass * dx
			ay[i] += inv * bj.Mass * dy
			ax[j] -= inv * bi.Mass * dx
			ay[j] -= inv * bi.Mass * dy

			// Soft core. Force is minus the gradient of the overlap potential,
			// divided by mass, so the pair conserves momentum.
			s2 := bi.R*bi.R + bj.R*bj.R
			if s2 < 1e-12 {
				continue
			}
			w := math.Exp(-dist2 / (2 * s2))
			if w < 1e-8 {
				continue
			}
			push := coreA * w / s2
			ax[i] -= push * dx / bi.Mass
			ay[i] -= push * dy / bi.Mass
			ax[j] += push * dx / bj.Mass
			ay[j] += push * dy / bj.Mass
		}
	}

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
}

// resolveContacts samples every Gaussian against the others. A hit stamps
// the edge and, when the centers are approaching, applies an impulse
// proportional to the winning sample.
func (s *Sim) resolveContacts(stamp bool) {
	if !stamp || s.rng == nil {
		return
	}
	n := len(s.Bodies)
	e := s.Restitution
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
			rel := (bi.VX-bj.VX)*nx + (bi.VY-bj.VY)*ny
			if rel > 1e-5 {
				invI := 1 / bi.Mass
				invJ := 1 / bj.Mass
				jimp := prop * (1 + e) * rel / (invI + invJ)
				bi.VX -= jimp * invI * nx
				bi.VY -= jimp * invI * ny
				bj.VX += jimp * invJ * nx
				bj.VY += jimp * invJ * ny
			}
			idx := i*n + j
			// One encounter per overlap. Refreshing Last every substep keeps
			// the edge young without counting each substep as a new collision.
			if s.Time-s.Last[idx] > 0.05 {
				s.Collisions++
			}
			s.Last[idx] = s.Time
			s.Last[j*n+i] = s.Time
		}
	}
}

func (s *Sim) resolveWalls() {
	e := s.Restitution
	for i := range s.Bodies {
		b := &s.Bodies[i]
		dist := math.Hypot(b.X, b.Y)
		// Keep the bulk of the blob inside the ring. Two sigma covers most of the mass.
		limit := s.WorldR - 2*b.R
		if limit < s.WorldR*0.15 {
			limit = s.WorldR * 0.15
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

// pageRank is weighted PageRank on the collision-age graph.
// The walk leaves j along edge j→i with probability proportional to the
// edge weight. A node whose incident weights are all zero is dangling and
// teleports uniformly. The returned vector sums to one.
func (s *Sim) pageRank() ([]float64, []float64) {
	n := len(s.Bodies)
	weights := make([]float64, n*n)
	strength := make([]float64, n)
	for i := 0; i < n; i++ {
		for j := i + 1; j < n; j++ {
			age := s.Time - s.Last[i*n+j]
			if age < 0 {
				age = 0
			}
			weights[i*n+j] = age
			weights[j*n+i] = age
			strength[i] += age
			strength[j] += age
		}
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
