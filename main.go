// Copyright 2026 The Zeitgeist Authors. All rights reserved.
// Use of this source code is governed by a BSD-style
// license that can be found in the LICENSE file.

// Command zeitgeist runs a 2D n-body simulation in which each Gaussian's mass
// is its PageRank on the graph of times since the last pairwise collision.
package main

import (
	"embed"
	"flag"
	"fmt"
	"io/fs"
	"log"
	"net"
	"net/http"
	"os/exec"
	"runtime"
)

//go:embed web
var webFS embed.FS

func main() {
	addr := flag.String("addr", "127.0.0.1:8080", "listen address")
	open := flag.Bool("open", true, "open a browser window")
	seed := flag.Int64("seed", 0, "initial placement seed, or 0 for the current time")
	flag.Parse()

	hub := newHub(*seed)
	go hub.loop()

	web, err := fs.Sub(webFS, "web")
	if err != nil {
		log.Fatal(err)
	}
	mux := http.NewServeMux()
	mux.HandleFunc("GET /events", hub.events)
	mux.HandleFunc("POST /cmd", hub.cmd)
	mux.HandleFunc("GET /warmup", hub.warmup)
	mux.Handle("/", noCache{http.FileServer(http.FS(web))})

	ln, err := net.Listen("tcp", *addr)
	if err != nil {
		log.Fatal(err)
	}
	url := fmt.Sprintf("http://%s", ln.Addr())
	log.Printf("zeitgeist %s", url)
	if *open {
		go func() { _ = openBrowser(url) }()
	}
	log.Fatal(http.Serve(ln, mux))
}

type noCache struct{ h http.Handler }

func (n noCache) ServeHTTP(w http.ResponseWriter, r *http.Request) {
	w.Header().Set("Cache-Control", "no-cache")
	n.h.ServeHTTP(w, r)
}

func openBrowser(url string) error {
	switch runtime.GOOS {
	case "linux":
		return exec.Command("xdg-open", url).Start()
	case "darwin":
		return exec.Command("open", url).Start()
	case "windows":
		return exec.Command("rundll32", "url.dll,FileProtocolHandler", url).Start()
	default:
		return fmt.Errorf("no browser opener for %s", runtime.GOOS)
	}
}
