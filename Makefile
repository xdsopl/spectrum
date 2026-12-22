
CFLAGS = -g -D_GNU_SOURCE=1 -W -Wall -O3 -std=c99 -fno-math-errno -ffinite-math-only -fno-rounding-math -fno-signaling-nans -fno-trapping-math -fcx-limited-range -fsingle-precision-constant $(shell sdl-config --cflags) $(shell pkg-config fftw3f --cflags)
LDLIBS = -lm -lasound $(shell sdl-config --libs) $(shell pkg-config fftw3f --libs)

all: spectrum

clean:
	rm -f spectrum *.o

spectrum: spectrum.o mmap_file.o pcm.o wav.o alsa.o window.o stft.o cqt.o trans.o


# the web page: the module for index.html, freestanding WebAssembly with
# the DSP library from https://github.com/aicodix/dsp, no Emscripten
DSP ?= ../dsp
WASMFLAGS = -ffreestanding -fvisibility=hidden --target=wasm32 -mbulk-memory -nostdlib -Wl,--export-dynamic,--export=__wasm_call_ctors
WASMFLAGS += -std=c++17 -W -Wall -O3 -ffast-math -fno-exceptions -fno-rtti -I. -I$(DSP)

web: web.wasm

web.wasm: web.cc web.hh quirks.hh
	clang++ $(WASMFLAGS) -o web.wasm web.cc

.PHONY: web
