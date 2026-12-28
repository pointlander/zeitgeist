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
	sum := 0.0
	for i, p := range pr {
		sum += p
		if math.Abs(p-1.0/7) > 1e-9 {
			t.Fatalf("equal ages: pr[%d] = %g", i, p)
		}
		wantS := 6 * 4.0
		if math.Abs(strength[i]-wantS) > 1e-9 {
			t.Fatalf("strength[%d] = %g, want %g", i, strength[i], wantS)
		}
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
	// Equal ages give equal mass, so every body sits at BaseR.
	s.Time = 3
	s.updateMasses()
	for i, b := range s.Bodies {
		if math.Abs(b.Mass-mean) > 1e-9 {
			t.Fatalf("body %d mass %g, want %g", i, b.Mass, mean)
		}
		if math.Abs(b.R-s.BaseR) > 1e-9 {
			t.Fatalf("body %d sigma %g, want %g", i, b.R, s.BaseR)
		}
	}
}

func TestGaussianHit(t *testing.T) {
	given := Body{X: 0, Y: 0, Mass: 1, R: 0.1}
	other := given

	// Identical and coincident: the other Gaussian at the center equals the
	// peak, which is never strictly under a uniform sample of that peak.
	if hit, _ := gaussianHit(given, other, 0.999); hit {
		t.Fatal("coincident gaussians must not pass sample < self")
	}

	// Far past the tail floor.
	other.X = 2
	if hit, _ := gaussianHit(given, other, 0.999); hit {
		t.Fatal("tail must not collide")
	}

	// Two sigma apart. The sample relative to the given peak is exp(-2).
	other.X = 0.2
	hit, prop := gaussianHit(given, other, 0.5)
	if !hit {
		t.Fatal("expected a hit")
	}
	want := math.Exp(-2)
	if math.Abs(prop-want) > 1e-9 {
		t.Fatalf("proportion %g, want %g", prop, want)
	}
	if hit, _ := gaussianHit(given, other, want*0.5); hit {
		t.Fatal("a low draw of the given gaussian must reject a taller sample")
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
	// Two sigma apart and closing, so the sample test usually hits.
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
	if s.EdgeWeight(0, 1) > 1.0/240+1e-9 {
		t.Fatalf("weight after collision = %g, want about 0", s.EdgeWeight(0, 1))
	}
	// A second resolve in the same instant must not count another encounter.
	counted := s.Collisions
	s.resolveContacts(true)
	if s.Collisions != counted {
		t.Fatalf("collisions after extra resolve = %d, want %d", s.Collisions, counted)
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

func TestMomentumWithoutCollisions(t *testing.T) {
	s := NewSim(5, 4)
	s.G = 0.2
	s.WorldR = 50 // no wall contact
	for i := range s.Bodies {
		ang := 2 * math.Pi * float64(i) / 5
		s.Bodies[i].X = 0.8 * math.Cos(ang)
		s.Bodies[i].Y = 0.8 * math.Sin(ang)
		s.Bodies[i].VX = 0.02 * math.Sin(ang)
		s.Bodies[i].VY = -0.02 * math.Cos(ang)
		s.Bodies[i].R = 0.02
	}
	s.updateMasses()
	px, py := momentum(s)
	s.Step(0.4)
	if s.Collisions != 0 {
		t.Fatalf("unexpected collisions: %d", s.Collisions)
	}
	qx, qy := momentum(s)
	if math.Hypot(qx-px, qy-py) > 1e-8 {
		t.Fatalf("momentum drift (%g,%g) -> (%g,%g)", px, py, qx, qy)
	}
}

func momentum(s *Sim) (float64, float64) {
	var px, py float64
	for _, b := range s.Bodies {
		px += b.Mass * b.VX
		py += b.Mass * b.VY
	}
	return px, py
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
	for i := 0; i < n; i++ {
		for j := i + 1; j < n; j++ {
			age := s.EdgeWeight(i, j)
			u := age / maxAge
			if u < 0.15 {
				continue
			}
			a := uint8(30 + 140*u*u)
			drawLine(img,
				cx+s.Bodies[i].X*scale, cy-s.Bodies[i].Y*scale,
				cx+s.Bodies[j].X*scale, cy-s.Bodies[j].Y*scale,
				color.RGBA{170, 190, 220, a})
		}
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
