// Copyright 2026 The Zeitgeist Authors. All rights reserved.
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

package main

import (
	"encoding/json"
	"fmt"
	"io"
	"net/http"
	"strconv"
	"sync"
	"time"
)

// Hub owns the simulation and fans each frame out to browser clients.
type Hub struct {
	mu   sync.Mutex
	sim  *Sim
	subs map[chan []byte]struct{}
}

func newHub(seed int64) *Hub {
	if seed == 0 {
		seed = time.Now().UnixNano()
	}
	return &Hub{
		sim:  NewSim(22, seed),
		subs: map[chan []byte]struct{}{},
	}
}

func (h *Hub) loop() {
	ticker := time.NewTicker(time.Second / 60)
	defer ticker.Stop()
	for range ticker.C {
		h.mu.Lock()
		if !h.sim.Paused {
			h.sim.Step((1.0 / 60) * h.sim.Speed)
		}
		payload, err := json.Marshal(h.sim.frame())
		h.mu.Unlock()
		if err != nil {
			continue
		}
		h.broadcast(payload)
	}
}

func (h *Hub) broadcast(msg []byte) {
	h.mu.Lock()
	defer h.mu.Unlock()
	for ch := range h.subs {
		select {
		case ch <- msg:
		default:
		}
	}
}

func (h *Hub) events(w http.ResponseWriter, r *http.Request) {
	flusher, ok := w.(http.Flusher)
	if !ok {
		http.Error(w, "streaming is not supported", http.StatusInternalServerError)
		return
	}
	w.Header().Set("Content-Type", "text/event-stream")
	w.Header().Set("Cache-Control", "no-cache")
	w.Header().Set("Connection", "keep-alive")

	ch := make(chan []byte, 2)
	h.mu.Lock()
	h.subs[ch] = struct{}{}
	snap, err := json.Marshal(h.sim.frame())
	h.mu.Unlock()
	defer func() {
		h.mu.Lock()
		delete(h.subs, ch)
		h.mu.Unlock()
	}()
	if err != nil {
		http.Error(w, err.Error(), http.StatusInternalServerError)
		return
	}

	fmt.Fprintf(w, "retry: 400\n\n")
	fmt.Fprintf(w, "data: %s\n\n", snap)
	flusher.Flush()

	for {
		select {
		case <-r.Context().Done():
			return
		case msg := <-ch:
			rc := http.NewResponseController(w)
			_ = rc.SetWriteDeadline(time.Now().Add(2 * time.Second))
			if _, err := fmt.Fprintf(w, "data: %s\n\n", msg); err != nil {
				return
			}
			flusher.Flush()
		}
	}
}

type command struct {
	Op      string   `json:"op"`
	N       int      `json:"n"`
	G       *float64 `json:"g"`
	Damping *float64 `json:"damping"`
	Speed   *float64 `json:"speed"`
	Paused  *bool    `json:"paused"`
	Active  *bool    `json:"active"`
	X       float64  `json:"x"`
	Y       float64  `json:"y"`
	Mode    float64  `json:"mode"`
}

func (h *Hub) cmd(w http.ResponseWriter, r *http.Request) {
	if r.Method != http.MethodPost {
		http.Error(w, "POST only", http.StatusMethodNotAllowed)
		return
	}
	body, err := io.ReadAll(io.LimitReader(r.Body, 1<<16))
	if err != nil {
		http.Error(w, err.Error(), http.StatusBadRequest)
		return
	}
	var c command
	if err := json.Unmarshal(body, &c); err != nil {
		http.Error(w, err.Error(), http.StatusBadRequest)
		return
	}

	h.mu.Lock()
	defer h.mu.Unlock()
	switch c.Op {
	case "paused":
		if c.Paused != nil {
			h.sim.Paused = *c.Paused
		}
	case "reset":
		n := c.N
		if n == 0 {
			n = len(h.sim.Bodies)
		}
		n = clampInt(n, 6, 56)
		next := NewSim(n, time.Now().UnixNano())
		next.G = h.sim.G
		next.Damping = h.sim.Damping
		next.Speed = h.sim.Speed
		next.Paused = h.sim.Paused
		h.sim = next
	case "tune":
		if c.G != nil {
			h.sim.G = clamp(*c.G, 0, 1.5)
		}
		if c.Damping != nil {
			h.sim.Damping = clamp(*c.Damping, 0.05, 0.99)
		}
		if c.Speed != nil {
			h.sim.Speed = clamp(*c.Speed, 0.1, 6)
		}
	case "pointer":
		active := false
		if c.Active != nil {
			active = *c.Active
		}
		h.sim.Pointer.Active = active
		h.sim.Pointer.X = clamp(c.X, -2, 2)
		h.sim.Pointer.Y = clamp(c.Y, -2, 2)
		switch {
		case c.Mode < 0:
			h.sim.Pointer.Mode = -1
		case c.Mode > 0:
			h.sim.Pointer.Mode = 1
		default:
			h.sim.Pointer.Mode = 0
		}
	default:
		http.Error(w, "unknown op", http.StatusBadRequest)
		return
	}
	w.Header().Set("Content-Type", "application/json")
	_ = json.NewEncoder(w).Encode(map[string]bool{"ok": true})
}

// warmup delays the response so a headless screenshot can catch the sim in motion.
func (h *Hub) warmup(w http.ResponseWriter, r *http.Request) {
	sec, _ := strconv.ParseFloat(r.URL.Query().Get("sec"), 64)
	sec = clamp(sec, 0, 20)
	if sec > 0 {
		timer := time.NewTimer(time.Duration(sec * float64(time.Second)))
		select {
		case <-timer.C:
		case <-r.Context().Done():
			timer.Stop()
			return
		}
	}
	w.Header().Set("Content-Type", "image/gif")
	w.Header().Set("Cache-Control", "no-store")
	// A 1×1 transparent GIF.
	_, _ = w.Write([]byte{
		0x47, 0x49, 0x46, 0x38, 0x39, 0x61, 0x01, 0x00, 0x01, 0x00,
		0x80, 0x00, 0x00, 0x00, 0x00, 0x00, 0xff, 0xff, 0xff, 0x21,
		0xf9, 0x04, 0x01, 0x00, 0x00, 0x00, 0x00, 0x2c, 0x00, 0x00,
		0x00, 0x00, 0x01, 0x00, 0x01, 0x00, 0x00, 0x02, 0x02, 0x44,
		0x01, 0x00, 0x3b,
	})
}

func clamp(v, lo, hi float64) float64 {
	if v < lo {
		return lo
	}
	if v > hi {
		return hi
	}
	return v
}

func clampInt(v, lo, hi int) int {
	if v < lo {
		return lo
	}
	if v > hi {
		return hi
	}
	return v
}
