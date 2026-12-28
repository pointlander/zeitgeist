// Copyright 2026 The Zeitgeist Authors. All rights reserved.
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

package main

import (
	"math"
	"sort"
)

const (
	// linkNear is the embedded length of a just-collided pair, as a fraction
	// of the oldest pair. Equal ages use the oldest length.
	linkNear = 0.48
)

// linkAge is how many seconds a quiet link takes to reach its full length.
// Past that the length stays put, so one ancient pair does not stretch every
// other distance.
const linkAge = 8.0

// linkLength is the relative rest length of a pair, from linkNear up to 1.
// It grows with the time since that pair last collided and then saturates.
func linkLength(age float64) float64 {
	if age < 0 {
		age = 0
	}
	u := age / linkAge
	if u > 1 {
		u = 1
	}
	return linkNear + (1-linkNear)*u
}

// meshEdges returns each undirected edge of the triangulation once.
// Two bodies and no triangle are the single link between them.
func meshEdges(n int, tris [][3]int) [][2]int {
	if n < 2 {
		return nil
	}
	if len(tris) == 0 {
		if n == 2 {
			return [][2]int{{0, 1}}
		}
		return nil
	}
	seen := make([]bool, n*n)
	edges := make([][2]int, 0, len(tris)*2)
	add := func(a, b int) {
		if a > b {
			a, b = b, a
		}
		if a < 0 || b >= n || seen[a*n+b] {
			return
		}
		seen[a*n+b] = true
		edges = append(edges, [2]int{a, b})
	}
	for _, t := range tris {
		add(t[0], t[1])
		add(t[1], t[2])
		add(t[2], t[0])
	}
	return edges
}

// delaunay is the Bowyer–Watson triangulation of a point set.
// Fewer than three points, or a fully collapsed set, yields no triangles.
func delaunay(xs, ys []float64) [][3]int {
	n := len(xs)
	if n < 3 || len(ys) != n {
		return nil
	}
	minX, minY := math.Inf(1), math.Inf(1)
	maxX, maxY := math.Inf(-1), math.Inf(-1)
	for i := 0; i < n; i++ {
		if xs[i] < minX {
			minX = xs[i]
		}
		if ys[i] < minY {
			minY = ys[i]
		}
		if xs[i] > maxX {
			maxX = xs[i]
		}
		if ys[i] > maxY {
			maxY = ys[i]
		}
	}
	span := math.Max(maxX-minX, maxY-minY)
	if span < 1e-8 {
		return nil
	}
	midX := (minX + maxX) / 2
	midY := (minY + maxY) / 2
	d := span * 40
	px := append(append([]float64{}, xs...), midX-2*d, midX+2*d, midX)
	py := append(append([]float64{}, ys...), midY-d, midY-d, midY+2*d)

	tris := [][3]int{{n, n + 1, n + 2}}
	for p := 0; p < n; p++ {
		src := tris
		bad := make([][3]int, 0, 8)
		kept := make([][3]int, 0, len(src))
		for _, t := range src {
			if inCircumcircle(px, py, t[0], t[1], t[2], p) {
				bad = append(bad, t)
			} else {
				kept = append(kept, t)
			}
		}
		type ek struct{ a, b int }
		count := make([]ek, 0, len(bad)*3)
		for _, t := range bad {
			count = append(count, ek{t[0], t[1]}, ek{t[1], t[2]}, ek{t[2], t[0]})
		}
		for i := range count {
			if count[i].a > count[i].b {
				count[i].a, count[i].b = count[i].b, count[i].a
			}
		}
		sort.Slice(count, func(i, j int) bool {
			if count[i].a != count[j].a {
				return count[i].a < count[j].a
			}
			return count[i].b < count[j].b
		})
		tris = kept
		for i := 0; i < len(count); {
			j := i + 1
			for j < len(count) && count[j] == count[i] {
				j++
			}
			if j-i == 1 {
				tris = append(tris, [3]int{count[i].a, count[i].b, p})
			}
			i = j
		}
	}
	out := make([][3]int, 0, len(tris))
	for _, t := range tris {
		if t[0] < n && t[1] < n && t[2] < n {
			out = append(out, t)
		}
	}
	return out
}

// inCircumcircle reports whether point p lies inside the circumcircle of
// triangle abc. A degenerate triangle contains nothing.
func inCircumcircle(xs, ys []float64, a, b, c, p int) bool {
	ax, ay := xs[a]-xs[p], ys[a]-ys[p]
	bx, by := xs[b]-xs[p], ys[b]-ys[p]
	cx, cy := xs[c]-xs[p], ys[c]-ys[p]
	orient := (xs[b]-xs[a])*(ys[c]-ys[a]) - (ys[b]-ys[a])*(xs[c]-xs[a])
	if math.Abs(orient) < 1e-14 {
		return false
	}
	a2 := ax*ax + ay*ay
	b2 := bx*bx + by*by
	c2 := cx*cx + cy*cy
	det := ax*(by*c2-cy*b2) - ay*(bx*c2-cx*b2) + a2*(bx*cy-by*cx)
	if orient < 0 {
		det = -det
	}
	return det > 1e-9
}

// classicalMDS embeds a symmetric distance matrix in 2D.
// dist is n*n and zero on the diagonal. Coordinates are centered.
func classicalMDS(dist []float64, n int) ([]float64, []float64, bool) {
	if n < 2 {
		return nil, nil, false
	}
	row := make([]float64, n)
	grand := 0.0
	d2 := make([]float64, n*n)
	for i := 0; i < n; i++ {
		for j := 0; j < n; j++ {
			v := dist[i*n+j] * dist[i*n+j]
			d2[i*n+j] = v
			row[i] += v
		}
		row[i] /= float64(n)
		grand += row[i]
	}
	grand /= float64(n)
	b := make([]float64, n*n)
	maxB := 0.0
	for i := 0; i < n; i++ {
		for j := 0; j < n; j++ {
			v := -0.5 * (d2[i*n+j] - row[i] - row[j] + grand)
			b[i*n+j] = v
			if av := math.Abs(v); av > maxB {
				maxB = av
			}
		}
	}
	if maxB < 1e-14 {
		return nil, nil, false
	}
	vals, vecs := jacobiEigen(b, n)
	i1, i2 := 0, 1
	if n > 2 {
		if vals[i2] > vals[i1] {
			i1, i2 = i2, i1
		}
		for i := 2; i < n; i++ {
			if vals[i] > vals[i1] {
				i2 = i1
				i1 = i
			} else if vals[i] > vals[i2] {
				i2 = i
			}
		}
	} else if vals[1] > vals[0] {
		i1, i2 = 1, 0
	}
	if vals[i1] < 1e-12 {
		return nil, nil, false
	}
	s1 := math.Sqrt(vals[i1])
	s2 := 0.0
	if i2 != i1 && vals[i2] > 0 {
		s2 = math.Sqrt(vals[i2])
	}
	x := make([]float64, n)
	y := make([]float64, n)
	for i := 0; i < n; i++ {
		x[i] = s1 * vecs[i*n+i1]
		if s2 > 0 {
			y[i] = s2 * vecs[i*n+i2]
		}
	}
	return x, y, true
}

// jacobiEigen returns eigenvalues and eigenvectors of a symmetric n×n matrix.
// vecs is stored row-major, one eigenvector per column.
func jacobiEigen(a []float64, n int) (vals, vecs []float64) {
	m := make([]float64, n*n)
	copy(m, a)
	v := make([]float64, n*n)
	for i := 0; i < n; i++ {
		v[i*n+i] = 1
	}
	for sweep := 0; sweep < 40; sweep++ {
		off := 0.0
		for p := 0; p < n; p++ {
			for q := p + 1; q < n; q++ {
				mpq := m[p*n+q]
				off += mpq * mpq
				if math.Abs(mpq) < 1e-15 {
					continue
				}
				mpp := m[p*n+p]
				mqq := m[q*n+q]
				tau := (mqq - mpp) / (2 * mpq)
				var t float64
				if tau >= 0 {
					t = 1 / (tau + math.Hypot(1, tau))
				} else {
					t = -1 / (-tau + math.Hypot(1, tau))
				}
				c := 1 / math.Hypot(1, t)
				s := t * c
				m[p*n+p] = mpp - t*mpq
				m[q*n+q] = mqq + t*mpq
				m[p*n+q] = 0
				m[q*n+p] = 0
				for k := 0; k < n; k++ {
					if k == p || k == q {
						continue
					}
					mkp := m[k*n+p]
					mkq := m[k*n+q]
					m[k*n+p] = c*mkp - s*mkq
					m[p*n+k] = m[k*n+p]
					m[k*n+q] = s*mkp + c*mkq
					m[q*n+k] = m[k*n+q]
				}
				for k := 0; k < n; k++ {
					vkp := v[k*n+p]
					vkq := v[k*n+q]
					v[k*n+p] = c*vkp - s*vkq
					v[k*n+q] = s*vkp + c*vkq
				}
			}
		}
		if off < 1e-16 {
			break
		}
	}
	vals = make([]float64, n)
	for i := 0; i < n; i++ {
		vals[i] = m[i*n+i]
	}
	return vals, v
}

// recenter subtracts the centroid.
func recenter(xs, ys []float64) {
	n := float64(len(xs))
	if n == 0 {
		return
	}
	var cx, cy float64
	for i := range xs {
		cx += xs[i]
		cy += ys[i]
	}
	cx /= n
	cy /= n
	for i := range xs {
		xs[i] -= cx
		ys[i] -= cy
	}
}

// fitRadius scales a centered cloud so its farthest point sits at radius.
// It returns the scale that was applied.
func fitRadius(xs, ys []float64, radius float64) float64 {
	maxR := 0.0
	for i := range xs {
		if r := math.Hypot(xs[i], ys[i]); r > maxR {
			maxR = r
		}
	}
	if maxR < 1e-8 {
		return 1
	}
	scale := radius / maxR
	for i := range xs {
		xs[i] *= scale
		ys[i] *= scale
	}
	return scale
}

// contain scales a centered cloud down so every point is inside radius.
func contain(xs, ys []float64, radius float64) float64 {
	maxR := 0.0
	for i := range xs {
		if r := math.Hypot(xs[i], ys[i]); r > maxR {
			maxR = r
		}
	}
	if maxR <= radius || maxR < 1e-8 {
		return 1
	}
	scale := radius / maxR
	for i := range xs {
		xs[i] *= scale
		ys[i] *= scale
	}
	return scale
}

// spread pushes every pair out to minSep. The centroid stays put.
func spread(xs, ys []float64, minSep float64) {
	n := len(xs)
	if n < 2 || minSep <= 0 {
		return
	}
	for sweep := 0; sweep < 16; sweep++ {
		moved := false
		for i := 0; i < n; i++ {
			for j := i + 1; j < n; j++ {
				dx := xs[j] - xs[i]
				dy := ys[j] - ys[i]
				dist := math.Hypot(dx, dy)
				if dist >= minSep {
					continue
				}
				moved = true
				if dist < 1e-8 {
					ang := 0.15 * float64(i+1) * float64(j+1)
					dx = math.Cos(ang)
					dy = math.Sin(ang)
					dist = 1e-8
				}
				push := (minSep - dist) / 2
				nx, ny := dx/dist, dy/dist
				xs[i] -= nx * push
				ys[i] -= ny * push
				xs[j] += nx * push
				ys[j] += ny * push
			}
		}
		if !moved {
			return
		}
	}
}

// alignOrthogonal rotates and possibly reflects xs, ys onto px, py.
// Both clouds are centered. pose is +1 or -1 from the previous fit; 0
// means there is no preference. The return value is the pose that was used.
// A previous pose is kept when its fit is within 6% of the best, so a
// nearly flat embedding does not mirror from one frame to the next.
func alignOrthogonal(xs, ys, px, py []float64, pose int) int {
	angPos, errPos := bestAngle(xs, ys, px, py, 1)
	angNeg, errNeg := bestAngle(xs, ys, px, py, -1)
	ang, flip, err := angPos, 1.0, errPos
	if errNeg < errPos {
		ang, flip, err = angNeg, -1, errNeg
	}
	if pose != 0 {
		want := 1.0
		wantAng, wantErr := angPos, errPos
		if pose < 0 {
			want = -1
			wantAng, wantErr = angNeg, errNeg
		}
		if wantErr <= err*1.06 {
			ang, flip = wantAng, want
		}
	}
	applyAlign(xs, ys, ang, flip)
	if flip < 0 {
		return -1
	}
	return 1
}

func bestAngle(xs, ys, px, py []float64, flip float64) (float64, float64) {
	eval := func(ang float64) float64 {
		c, s := math.Cos(ang), math.Sin(ang)
		err := 0.0
		for i := range xs {
			yv := ys[i] * flip
			x := c*xs[i] - s*yv
			y := s*xs[i] + c*yv
			dx := x - px[i]
			dy := y - py[i]
			err += dx*dx + dy*dy
		}
		return err
	}
	const steps = 36
	bestAng := 0.0
	best := math.Inf(1)
	for k := 0; k < steps; k++ {
		ang := float64(k) * 2 * math.Pi / float64(steps)
		if err := eval(ang); err < best {
			best = err
			bestAng = ang
		}
	}
	ang := bestAng
	step := math.Pi / float64(steps)
	for step > 1e-4 {
		if err := eval(ang + step); err < best {
			best = err
			ang += step
			continue
		}
		if err := eval(ang - step); err < best {
			best = err
			ang -= step
			continue
		}
		step *= 0.5
	}
	return ang, best
}

func applyAlign(xs, ys []float64, ang, flip float64) {
	c, s := math.Cos(ang), math.Sin(ang)
	for i := range xs {
		yv := ys[i] * flip
		x := c*xs[i] - s*yv
		y := s*xs[i] + c*yv
		xs[i], ys[i] = x, y
	}
}
