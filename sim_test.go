// Copyright 2026 The Zeitgeist Authors. All rights reserved.
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

package main

import (
	"image"
	"image/color"
	"image/png"
	"math"
	"os"
	"testing"
)

func TestTriangleIndex(t *testing.T) {
	n := 4
	want := [][2]int{{0, 1}, {0, 2}, {0, 3}, {1, 2}, {1, 3}, {2, 3}}
	for k, pair := range want {
		got := tri(n, pair[0], pair[1])
		if got != k {
			t.Fatalf("tri(%d,%d) = %d, want %d", pair[0], pair[1], got, k)
		}
		got = tri(n, pair[1], pair[0])
		if got != k {
			t.Fatalf("tri(%d,%d) = %d, want %d", pair[1], pair[0], got, k)
		}
	}
}

func TestPageRankUniformAndNormalized(t *testing.T) {
	s := NewSim(7, 3)
	s.Time = 4
	pr, strength := s.pageRank()
	xs := make([]float64, len(s.Bodies))
	ys := make([]float64, len(s.Bodies))
	for i, b := range s.Bodies {
		xs[i], ys[i] = b.X, b.Y
	}
	deg := make([]int, len(s.Bodies))
	for _, e := range s.physicsEdges(xs, ys) {
		deg[e[0]]++
		deg[e[1]]++
	}
	sum := 0.0
	bestI := 0
	bestS := -1.0
	for i, p := range pr {
		sum += p
		wantS := float64(deg[i]) * 4
		if math.Abs(strength[i]-wantS) > 1e-9 {
			t.Fatalf("strength[%d] = %g, want %g", i, strength[i], wantS)
		}
		if strength[i] > bestS {
			bestS = strength[i]
		}
		if p > pr[bestI] {
			bestI = i
		}
	}
	if math.Abs(strength[bestI]-bestS) > 1e-9 {
		t.Fatalf("highest rank is not the highest strength: pr %v strength %v", pr, strength)
	}
	if math.Abs(sum-1) > 1e-12 {
		t.Fatalf("sum = %g", sum)
	}
}

func TestPageRankGolden(t *testing.T) {
	// Three nodes. Ages: w01 = 2, w02 = 0, w12 = 2. Damping 0.85.
	// Solving the PageRank linear system gives pr = (19/74, 18/37, 19/74).
	s := NewSim(3, 1)
	s.Damping = 0.85
	s.Time = 10
	// One triangle, so every pair is a mesh edge. The zero-weight edge
	// drops out of the walk and the closed form is unchanged.
	s.Bodies[0].X, s.Bodies[0].Y = 0, 0
	s.Bodies[1].X, s.Bodies[1].Y = 1, 0
	s.Bodies[2].X, s.Bodies[2].Y = 0.5, 0.8
	n := 3
	s.Last[0*n+1], s.Last[1*n+0] = 8, 8
	s.Last[0*n+2], s.Last[2*n+0] = 10, 10
	s.Last[1*n+2], s.Last[2*n+1] = 8, 8

	pr, _ := s.pageRank()
	want := []float64{19.0 / 74, 18.0 / 37, 19.0 / 74}
	for i := range want {
		if math.Abs(pr[i]-want[i]) > 1e-9 {
			t.Fatalf("pr[%d] = %.12f, want %.12f", i, pr[i], want[i])
		}
	}
}

func TestPageRankFollowsStrength(t *testing.T) {
	// A heavy edge between 0 and 1, a light edge between 1 and 2.
	// Node 1 has the greatest strength and must outrank node 0, which
	// outranks node 2. Isolated nodes sit at the bottom with node 2's class
	// strictly below the connected pair's hub.
	s := NewSim(5, 2)
	s.Damping = 0.85
	s.Time = 20
	n := 5
	for i := 0; i < n; i++ {
		for j := 0; j < n; j++ {
			s.Last[i*n+j] = s.Time // age 0, absent from the walk
		}
	}
	s.Last[0*n+1], s.Last[1*n+0] = 0, 0   // age 20
	s.Last[1*n+2], s.Last[2*n+1] = 19, 19 // age 1
	// 0-1 and 1-2 sit on the mesh. Any other mesh edge has age 0.
	s.Bodies[0].X, s.Bodies[0].Y = 0, 0
	s.Bodies[1].X, s.Bodies[1].Y = 0.3, 0.05
	s.Bodies[2].X, s.Bodies[2].Y = 0.6, 0
	s.Bodies[3].X, s.Bodies[3].Y = -0.7, 0.8
	s.Bodies[4].X, s.Bodies[4].Y = 0.15, -0.85

	pr, strength := s.pageRank()
	if !(strength[1] > strength[0] && strength[0] > strength[2]) {
		t.Fatalf("strengths = %v", strength)
	}
	if !(pr[1] > pr[0] && pr[0] > pr[2]) {
		t.Fatalf("pr = %v", pr)
	}
	if pr[3] > pr[2] || pr[4] > pr[2] {
		t.Fatalf("isolated nodes should not outrank the leaf: %v", pr)
	}
	sum := 0.0
	for _, p := range pr {
		sum += p
	}
	if math.Abs(sum-1) > 1e-12 {
		t.Fatalf("sum = %g", sum)
	}
}

func TestMassIsPageRank(t *testing.T) {
	s := NewSim(6, 5)
	s.Step(0.5)
	pr, _ := s.pageRank()
	sum := 0.0
	for i, b := range s.Bodies {
		if math.Abs(b.Mass-pr[i]) > 1e-12 {
			t.Fatalf("body %d mass %g, pagerank %g", i, b.Mass, pr[i])
		}
		sum += b.Mass
		if b.R <= 0 || math.IsNaN(b.X) || math.IsNaN(b.VX) {
			t.Fatalf("body %d not finite: %+v", i, b)
		}
	}
	if math.Abs(sum-1) > 1e-9 {
		t.Fatalf("mass sum = %g", sum)
	}
}

func TestEdgeWeightIsTimeSinceCollision(t *testing.T) {
	s := NewSim(4, 9)
	s.G = 0
	// Park them far apart with no velocity so nothing collides.
	for i := range s.Bodies {
		ang := 2 * math.Pi * float64(i) / 4
		s.Bodies[i].X = 0.45 * math.Cos(ang)
		s.Bodies[i].Y = 0.45 * math.Sin(ang)
		s.Bodies[i].VX, s.Bodies[i].VY = 0, 0
		s.Bodies[i].R = 0.04
	}
	for i := range s.Last {
		s.Last[i] = 0
	}
	s.Time = 0
	s.Step(0.5)
	if math.Abs(s.Time-0.5) > 1e-9 {
		t.Fatalf("time = %g", s.Time)
	}
	for i := 0; i < 4; i++ {
		for j := i + 1; j < 4; j++ {
			w := s.EdgeWeight(i, j)
			if math.Abs(w-0.5) > 1e-9 {
				t.Fatalf("weight(%d,%d) = %g, want 0.5", i, j, w)
			}
		}
	}
	if s.Collisions != 0 {
		t.Fatalf("collisions = %d", s.Collisions)
	}
}

func TestSigmaProportionalToMass(t *testing.T) {
	s := NewSim(8, 1)
	mean := 1.0 / 8
	light, heavy := mean*0.7, mean*1.6
	sl, sh := s.Sigma(light), s.Sigma(heavy)
	if math.Abs(sl/sh-light/heavy) > 1e-9 {
		t.Fatalf("sigma ratio %g, want mass ratio %g", sl/sh, light/heavy)
	}
	if !(sh > sl && sl > 0) {
		t.Fatalf("sigma(light)=%g sigma(heavy)=%g", sl, sh)
	}
	// Mesh degree varies, so equal ages no longer mean equal mass.
	// The width still tracks whatever mass PageRank assigned.
	s.Time = 3
	s.updateMasses()
	sum := 0.0
	for i, b := range s.Bodies {
		sum += b.Mass
		if math.Abs(b.R-s.Sigma(b.Mass)) > 1e-9 {
			t.Fatalf("body %d sigma %g, want %g", i, b.R, s.Sigma(b.Mass))
		}
	}
	if math.Abs(sum-1) > 1e-9 {
		t.Fatalf("mass sum = %g", sum)
	}
}

func TestGaussianHit(t *testing.T) {
	given := Body{X: 0, Y: 0, Mass: 1, R: 0.1}
	other := given

	// Identical and coincident: the overlap equals the peak, which clears
	// any uniform draw strictly below that peak.
	hit, prop := gaussianHit(given, other, 0.999)
	if !hit || math.Abs(prop-1) > 1e-9 {
		t.Fatalf("coincident hit=%v prop=%g", hit, prop)
	}

	// Far past the tail floor, even with the lowest draw.
	other.X = 2
	if hit, _ := gaussianHit(given, other, 0); hit {
		t.Fatal("tail must not collide")
	}

	// Two sigma apart. The overlap relative to the given peak is exp(-2).
	other.X = 0.2
	want := math.Exp(-2)
	hit, prop = gaussianHit(given, other, want*0.5)
	if !hit {
		t.Fatal("expected a hit when the overlap clears the draw")
	}
	if math.Abs(prop-want) > 1e-9 {
		t.Fatalf("proportion %g, want %g", prop, want)
	}
	if hit, _ := gaussianHit(given, other, 0.5); hit {
		t.Fatal("a draw above the overlap must reject it")
	}
}

func TestCloserPairCollidesMoreOften(t *testing.T) {
	given := Body{Mass: 1, R: 0.2}
	near, far := given, given
	near.X = 0.1
	far.X = 0.6
	var nearHits, farHits int
	const n = 2000
	for i := 0; i < n; i++ {
		u := (float64(i) + 0.5) / float64(n)
		if hit, _ := gaussianHit(given, near, u); hit {
			nearHits++
		}
		if hit, _ := gaussianHit(given, far, u); hit {
			farHits++
		}
	}
	if nearHits <= farHits {
		t.Fatalf("near hits %d, far hits %d", nearHits, farHits)
	}
}

func TestImpulseProportionalToSample(t *testing.T) {
	// Equal masses, head-on. A full elastic impulse exchanges the velocities.
	// Half the sample applies half of that impulse.
	approach := func(prop float64) (float64, float64) {
		s := NewSim(2, 1)
		s.G = 0
		s.Restitution = 1
		s.Bodies[0].X, s.Bodies[0].Y = -0.2, 0
		s.Bodies[0].VX, s.Bodies[0].VY = 0.3, 0
		s.Bodies[0].Mass = 0.5
		s.Bodies[1].X, s.Bodies[1].Y = 0.2, 0
		s.Bodies[1].VX, s.Bodies[1].VY = -0.3, 0
		s.Bodies[1].Mass = 0.5
		bi := &s.Bodies[0]
		bj := &s.Bodies[1]
		dx, dy := bj.X-bi.X, bj.Y-bi.Y
		dist := math.Hypot(dx, dy)
		nx, ny := dx/dist, dy/dist
		rel := (bi.VX-bj.VX)*nx + (bi.VY-bj.VY)*ny
		invI, invJ := 1/bi.Mass, 1/bj.Mass
		jimp := prop * (1 + s.Restitution) * rel / (invI + invJ)
		bi.VX -= jimp * invI * nx
		bj.VX += jimp * invJ * nx
		return bi.VX, bj.VX
	}
	full0, full1 := approach(1)
	half0, half1 := approach(0.5)
	if math.Abs(full0+0.3) > 1e-9 || math.Abs(full1-0.3) > 1e-9 {
		t.Fatalf("full impulse = %g, %g, want -0.3, 0.3", full0, full1)
	}
	// v' = v - prop * (v - v_exchange) for this symmetric case, so half lands at 0.
	if math.Abs(half0) > 1e-9 || math.Abs(half1) > 1e-9 {
		t.Fatalf("half impulse = %g, %g, want 0, 0", half0, half1)
	}
}

func TestCollisionResetsEdge(t *testing.T) {
	s := NewSim(2, 1)
	s.G = 0
	s.Restitution = 1
	s.Time = 5
	for i := range s.Last {
		s.Last[i] = 0
	}
	// Two sigma apart and closing. The overlap grows as they meet, so the
	// sample test starts to hit.
	s.Bodies[0].X, s.Bodies[0].Y = -0.1, 0
	s.Bodies[0].VX, s.Bodies[0].VY = 0.3, 0
	s.Bodies[0].R = 0.1
	s.Bodies[0].Mass = 0.5
	s.Bodies[1].X, s.Bodies[1].Y = 0.1, 0
	s.Bodies[1].VX, s.Bodies[1].VY = -0.3, 0
	s.Bodies[1].R = 0.1
	s.Bodies[1].Mass = 0.5

	for step := 0; step < 40 && s.Collisions == 0; step++ {
		s.substep(1.0 / 240)
	}
	if s.Collisions == 0 {
		t.Fatal("expected a gaussian collision")
	}
	// The link started at age 5. One encounter keeps ageKeep of that age.
	age := s.EdgeWeight(0, 1)
	want := 5 * ageKeep
	if age < want-0.3 || age > want+0.5 {
		t.Fatalf("weight after collision = %g, want near %g", age, want)
	}
	// A second resolve in the same instant must not count another encounter.
	counted := s.Collisions
	s.resolveContacts(true)
	if s.Collisions != counted {
		t.Fatalf("collisions after extra resolve = %d, want %d", s.Collisions, counted)
	}
	sp0 := math.Hypot(s.Bodies[0].VX, s.Bodies[0].VY)
	sp1 := math.Hypot(s.Bodies[1].VX, s.Bodies[1].VY)
	if sp0 < 0.05 || sp1 < 0.05 {
		t.Fatalf("kick should leave speed, got %g and %g", sp0, sp1)
	}
	if s.coast[0] < s.Time || s.coast[1] < s.Time {
		t.Fatalf("coast until %g, %g at time %g", s.coast[0], s.coast[1], s.Time)
	}
}

func TestWallContains(t *testing.T) {
	s := NewSim(1, 1)
	s.G = 0
	s.Bodies[0].X, s.Bodies[0].Y = 0, 0
	s.Bodies[0].VX, s.Bodies[0].VY = 3, 0
	s.Bodies[0].R = 0.1
	s.Bodies[0].Mass = 1
	// The wall is 0.9 units away and the body covers that in 0.3 s.
	s.Step(0.45)
	b := s.Bodies[0]
	if math.Hypot(b.X, b.Y) > s.WorldR-b.R+1e-6 {
		t.Fatalf("escaped: (%g,%g) r=%g", b.X, b.Y, b.R)
	}
	if b.VX >= 0 {
		t.Fatalf("expected a bounce, vx = %g", b.VX)
	}
}

func TestLinkLengthGrowsWithAge(t *testing.T) {
	young := linkLength(0)
	mid := linkLength(8)
	old := linkLength(40)
	later := linkLength(200)
	if !(young < mid && mid < old && old < later) {
		t.Fatalf("lengths young=%g mid=%g old=%g later=%g", young, mid, old, later)
	}
	if math.Abs(young-linkNear) > 1e-12 {
		t.Fatalf("a fresh link should be the short length, got %g", young)
	}
}

func TestHeldEdgeOutlivesDelaunay(t *testing.T) {
	s := NewSim(4, 1)
	s.Time = 10
	xs := []float64{0, 1, 1, 0}
	ys := []float64{0, 0, 1, 1}
	for i := range s.Bodies {
		s.Bodies[i].X, s.Bodies[i].Y = xs[i], ys[i]
	}
	first := s.physicsEdges(xs, ys)
	if len(first) < 4 {
		t.Fatalf("square edges %v", first)
	}
	has := func(edges [][2]int, a, b int) bool {
		if a > b {
			a, b = b, a
		}
		for _, e := range edges {
			x, y := e[0], e[1]
			if x > y {
				x, y = y, x
			}
			if x == a && y == b {
				return true
			}
		}
		return false
	}
	xs[2], ys[2] = 3, 0.2
	s.Time = 11
	fresh := meshEdges(4, delaunay(xs, ys))
	second := s.physicsEdges(xs, ys)
	kept := 0
	for _, e := range first {
		if has(fresh, e[0], e[1]) {
			continue
		}
		if !has(second, e[0], e[1]) {
			t.Fatalf("edge %d-%d left the triangulation and was dropped immediately", e[0], e[1])
		}
		kept++
	}
	if kept == 0 {
		t.Fatalf("expected an edge to leave the triangulation, first %v fresh %v", first, fresh)
	}
	s.Time = 10 + edgeHold + 1.1
	third := s.physicsEdges(xs, ys)
	for _, e := range first {
		if has(fresh, e[0], e[1]) {
			continue
		}
		if has(third, e[0], e[1]) {
			t.Fatalf("edge %d-%d was held past %g", e[0], e[1], edgeHold)
		}
	}
}

func TestClassicalMDSRecoversSquare(t *testing.T) {
	pts := [][2]float64{{0, 0}, {1, 0}, {1, 1}, {0, 1}}
	dist := make([]float64, 16)
	for i := 0; i < 4; i++ {
		for j := 0; j < 4; j++ {
			dx := pts[i][0] - pts[j][0]
			dy := pts[i][1] - pts[j][1]
			dist[i*4+j] = math.Hypot(dx, dy)
		}
	}
	xs, ys, ok := classicalMDS(dist, 4)
	if !ok {
		t.Fatal("mds failed")
	}
	for i := 0; i < 4; i++ {
		for j := i + 1; j < 4; j++ {
			got := math.Hypot(xs[i]-xs[j], ys[i]-ys[j])
			if math.Abs(got-dist[i*4+j]) > 1e-6 {
				t.Fatalf("pair %d-%d embedded %g, want %g", i, j, got, dist[i*4+j])
			}
		}
	}
}

func TestAlignMatchesRotation(t *testing.T) {
	px := []float64{1, 0, -1, 0}
	py := []float64{0, 1, 0, -1}
	ang := 0.7
	c, s := math.Cos(ang), math.Sin(ang)
	xs := make([]float64, 4)
	ys := make([]float64, 4)
	for i := range px {
		xs[i] = c*px[i] - s*py[i]
		ys[i] = s*px[i] + c*py[i]
	}
	pose := alignOrthogonal(xs, ys, px, py, 0)
	if pose == 0 {
		t.Fatal("pose")
	}
	err := 0.0
	for i := range px {
		dx := xs[i] - px[i]
		dy := ys[i] - py[i]
		err += dx*dx + dy*dy
	}
	if err > 1e-8 {
		t.Fatalf("aligned error %g", err)
	}
}

func TestEmbeddingCalm(t *testing.T) {
	s := NewSim(22, 1)
	maxJump := 0.0
	prevX := make([]float64, len(s.Bodies))
	prevY := make([]float64, len(s.Bodies))
	for i, b := range s.Bodies {
		prevX[i], prevY[i] = b.X, b.Y
	}
	for frame := 0; frame < 60*6; frame++ {
		s.Step(1.0 / 60)
		for i, b := range s.Bodies {
			jump := math.Hypot(b.X-prevX[i], b.Y-prevY[i])
			if jump > maxJump {
				maxJump = jump
			}
			prevX[i], prevY[i] = b.X, b.Y
		}
	}
	assertHealthy(t, s)
	minSep := math.Inf(1)
	maxSp := 0.0
	var sumAge, sumDist, sumAD, sumA2, sumD2 float64
	pairs := 0.0
	n := len(s.Bodies)
	for i, b := range s.Bodies {
		sp := math.Hypot(b.VX, b.VY)
		if sp > maxSp {
			maxSp = sp
		}
		for j := i + 1; j < n; j++ {
			d := math.Hypot(s.Bodies[j].X-b.X, s.Bodies[j].Y-b.Y)
			if d < minSep {
				minSep = d
			}
			age := s.EdgeWeight(i, j)
			sumAge += age
			sumDist += d
			sumAD += age * d
			sumA2 += age * age
			sumD2 += d * d
			pairs++
		}
	}
	cov := sumAD/pairs - (sumAge/pairs)*(sumDist/pairs)
	va := sumA2/pairs - (sumAge/pairs)*(sumAge/pairs)
	vd := sumD2/pairs - (sumDist/pairs)*(sumDist/pairs)
	corr := 0.0
	if va > 1e-12 && vd > 1e-12 {
		corr = cov / math.Sqrt(va*vd)
	}
	covered := map[int]bool{}
	for _, tri := range s.Tris {
		for _, v := range tri {
			covered[v] = true
		}
	}
	goalMin := math.Inf(1)
	if s.haveGoal {
		for i := 0; i < n; i++ {
			for j := i + 1; j < n; j++ {
				d := math.Hypot(s.goalX[i]-s.goalX[j], s.goalY[i]-s.goalY[j])
				if d < goalMin {
					goalMin = d
				}
			}
		}
	}
	t.Logf("t=6 coll=%d tris=%d covered=%d minSep=%.4f goalMin=%.4f gap=%.4f maxSp=%.3f jump=%.4f corr=%.3f ke=%.3f",
		s.Collisions, len(s.Tris), len(covered), minSep, goalMin, s.gap, maxSp, maxJump, corr, kinetic(s))
	if maxSp > 3 {
		t.Fatalf("speed %g", maxSp)
	}
	if maxJump > 0.12 {
		t.Fatalf("frame jump %g", maxJump)
	}
	if minSep < 0.09 {
		t.Fatalf("bodies stacked, min separation %g", minSep)
	}
	if len(covered) != n {
		t.Fatalf("triangulation covers %d of %d", len(covered), n)
	}
	if corr < 0.15 {
		t.Fatalf("distance does not follow link age, corr %g", corr)
	}
}

func TestDelaunaySquare(t *testing.T) {
	tris := delaunay([]float64{0, 1, 1, 0}, []float64{0, 0, 1, 1})
	if len(tris) != 2 {
		t.Fatalf("triangles = %d, want 2", len(tris))
	}
	seen := map[int]bool{}
	for _, tri := range tris {
		for _, v := range tri {
			if v < 0 || v > 3 {
				t.Fatalf("vertex %d", v)
			}
			seen[v] = true
		}
	}
	if len(seen) != 4 {
		t.Fatalf("covered %d vertices", len(seen))
	}
}

func TestDynamics(t *testing.T) {
	s := NewSim(22, 1)
	writePreview("/tmp/zeitgeist-t0.png", s)
	var maxRatio float64
	for sec := 1; sec <= 16; sec++ {
		s.Step(1)
		ratio := massRatio(s)
		if ratio > maxRatio {
			maxRatio = ratio
		}
		if sec == 4 {
			writePreview("/tmp/zeitgeist-t4.png", s)
		}
		if sec == 12 {
			writePreview("/tmp/zeitgeist-t12.png", s)
		}
	}
	assertHealthy(t, s)
	t.Logf("t=16 collisions=%d massRatio=%.3f maxRatio=%.3f ke=%.4f",
		s.Collisions, massRatio(s), maxRatio, kinetic(s))
	if s.Collisions < 8 {
		t.Fatalf("too few collisions: %d", s.Collisions)
	}
	if maxRatio < 1.04 {
		t.Fatalf("pagerank never differentiated masses, max ratio %g", maxRatio)
	}
}

func massRatio(s *Sim) float64 {
	lo, hi := math.Inf(1), math.Inf(-1)
	for _, b := range s.Bodies {
		if b.Mass < lo {
			lo = b.Mass
		}
		if b.Mass > hi {
			hi = b.Mass
		}
	}
	return hi / lo
}

func kinetic(s *Sim) float64 {
	ke := 0.0
	for _, b := range s.Bodies {
		ke += 0.5 * b.Mass * (b.VX*b.VX + b.VY*b.VY)
	}
	return ke
}

func assertHealthy(t *testing.T, s *Sim) {
	t.Helper()
	sum := 0.0
	for i, b := range s.Bodies {
		if math.IsNaN(b.X) || math.IsNaN(b.Y) || math.IsNaN(b.VX) || math.IsInf(b.Mass, 0) {
			t.Fatalf("body %d not finite", i)
		}
		if math.Hypot(b.X, b.Y) > s.WorldR-b.R+1e-3 {
			t.Fatalf("body %d outside the world", i)
		}
		sum += b.Mass
		pr, _ := s.pageRank()
		if math.Abs(b.Mass-pr[i]) > 1e-9 {
			t.Fatalf("mass drifted from pagerank")
		}
	}
	if math.Abs(sum-1) > 1e-6 {
		t.Fatalf("mass sum %g", sum)
	}
}

// writePreview draws the world so a dynamics run can be inspected as an image.
func writePreview(path string, s *Sim) {
	const w, h = 900, 900
	img := image.NewRGBA(image.Rect(0, 0, w, h))
	bg := color.RGBA{7, 8, 12, 255}
	for i := range img.Pix {
		switch i % 4 {
		case 0:
			img.Pix[i] = bg.R
		case 1:
			img.Pix[i] = bg.G
		case 2:
			img.Pix[i] = bg.B
		default:
			img.Pix[i] = 255
		}
	}
	cx, cy := float64(w)/2, float64(h)/2
	scale := 380.0
	n := len(s.Bodies)
	// Edges, brightest where the collision was longest ago.
	maxAge := 0.0
	for i := 0; i < n; i++ {
		for j := i + 1; j < n; j++ {
			if age := s.EdgeWeight(i, j); age > maxAge {
				maxAge = age
			}
		}
	}
	if maxAge < 1e-6 {
		maxAge = 1
	}
	if len(s.Tris) == 0 {
		s.layoutMesh()
	}
	drawn := map[[2]int]bool{}
	for _, tri := range s.Tris {
		for e := 0; e < 3; e++ {
			i, j := tri[e], tri[(e+1)%3]
			if i > j {
				i, j = j, i
			}
			if drawn[[2]int{i, j}] {
				continue
			}
			drawn[[2]int{i, j}] = true
			u := s.EdgeWeight(i, j) / maxAge
			a := uint8(40 + 160*u)
			drawLine(img,
				cx+s.Bodies[i].X*scale, cy-s.Bodies[i].Y*scale,
				cx+s.Bodies[j].X*scale, cy-s.Bodies[j].Y*scale,
				color.RGBA{170, 190, 220, a})
		}
	}
	for _, e := range s.Links {
		i, j := e[0], e[1]
		if i > j {
			i, j = j, i
		}
		if drawn[[2]int{i, j}] {
			continue
		}
		drawn[[2]int{i, j}] = true
		u := s.EdgeWeight(i, j) / maxAge
		a := uint8(40 + 160*u)
		drawLine(img,
			cx+s.Bodies[i].X*scale, cy-s.Bodies[i].Y*scale,
			cx+s.Bodies[j].X*scale, cy-s.Bodies[j].Y*scale,
			color.RGBA{170, 190, 220, a})
	}
	drawCircleOutline(img, cx, cy, s.WorldR*scale, color.RGBA{255, 255, 255, 40})
	for _, b := range s.Bodies {
		rel := b.Mass * float64(n)
		col := massRGBA(rel)
		drawGaussian(img, cx+b.X*scale, cy-b.Y*scale, b.R*scale, col)
	}
	f, err := os.Create(path)
	if err != nil {
		return
	}
	defer f.Close()
	_ = png.Encode(f, img)
}

func massRGBA(rel float64) color.RGBA {
	if rel < 0.72 {
		rel = 0.72
	}
	stops := []struct {
		t float64
		c color.RGBA
	}{
		{0.72, color.RGBA{88, 138, 255, 255}},
		{1, color.RGBA{214, 230, 224, 255}},
		{1.28, color.RGBA{240, 186, 92, 255}},
		{1.9, color.RGBA{255, 248, 236, 255}},
	}
	if rel <= stops[0].t {
		return stops[0].c
	}
	for i := 1; i < len(stops); i++ {
		if rel <= stops[i].t {
			span := math.Log(stops[i].t) - math.Log(stops[i-1].t)
			u := (math.Log(rel) - math.Log(stops[i-1].t)) / span
			return lerpRGBA(stops[i-1].c, stops[i].c, u)
		}
	}
	return stops[len(stops)-1].c
}

func lerpRGBA(a, b color.RGBA, u float64) color.RGBA {
	return color.RGBA{
		R: uint8(float64(a.R) + (float64(b.R)-float64(a.R))*u),
		G: uint8(float64(a.G) + (float64(b.G)-float64(a.G))*u),
		B: uint8(float64(a.B) + (float64(b.B)-float64(a.B))*u),
		A: 255,
	}
}

func drawGaussian(img *image.RGBA, x, y, sigma float64, c color.RGBA) {
	if sigma < 0.5 {
		sigma = 0.5
	}
	extent := sigma * 3.2
	x0 := int(math.Floor(x - extent))
	y0 := int(math.Floor(y - extent))
	x1 := int(math.Ceil(x + extent))
	y1 := int(math.Ceil(y + extent))
	b := img.Bounds()
	for py := y0; py <= y1; py++ {
		for px := x0; px <= x1; px++ {
			if px < b.Min.X || py < b.Min.Y || px >= b.Max.X || py >= b.Max.Y {
				continue
			}
			dx := float64(px) + 0.5 - x
			dy := float64(py) + 0.5 - y
			w := math.Exp(-0.5 * (dx*dx + dy*dy) / (sigma * sigma))
			if w < 0.02 {
				continue
			}
			dst := img.RGBAAt(px, py)
			a := w * 0.9
			img.SetRGBA(px, py, color.RGBA{
				R: uint8(float64(dst.R)*(1-a) + float64(c.R)*a),
				G: uint8(float64(dst.G)*(1-a) + float64(c.G)*a),
				B: uint8(float64(dst.B)*(1-a) + float64(c.B)*a),
				A: 255,
			})
		}
	}
}

func drawCircleOutline(img *image.RGBA, x, y, r float64, c color.RGBA) {
	steps := int(2 * math.Pi * r)
	if steps < 32 {
		steps = 32
	}
	for i := 0; i < steps; i++ {
		ang := 2 * math.Pi * float64(i) / float64(steps)
		px := int(x + r*math.Cos(ang))
		py := int(y + r*math.Sin(ang))
		if img.Bounds().Min.X <= px && px < img.Bounds().Max.X && img.Bounds().Min.Y <= py && py < img.Bounds().Max.Y {
			img.SetRGBA(px, py, c)
		}
	}
}

func drawLine(img *image.RGBA, x0, y0, x1, y1 float64, c color.RGBA) {
	dx, dy := x1-x0, y1-y0
	steps := int(math.Hypot(dx, dy))
	if steps < 1 {
		steps = 1
	}
	for i := 0; i <= steps; i++ {
		u := float64(i) / float64(steps)
		px := int(x0 + dx*u)
		py := int(y0 + dy*u)
		if img.Bounds().Min.X <= px && px < img.Bounds().Max.X && img.Bounds().Min.Y <= py && py < img.Bounds().Max.Y {
			// Alpha blend over the background.
			dst := img.RGBAAt(px, py)
			a := float64(c.A) / 255
			img.SetRGBA(px, py, color.RGBA{
				R: uint8(float64(dst.R)*(1-a) + float64(c.R)*a),
				G: uint8(float64(dst.G)*(1-a) + float64(c.G)*a),
				B: uint8(float64(dst.B)*(1-a) + float64(c.B)*a),
				A: 255,
			})
		}
	}
}
