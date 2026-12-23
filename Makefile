
# the module for index.html: freestanding WebAssembly with the DSP library
# from https://github.com/aicodix/dsp, no Emscripten
DSP ?= ../dsp
CXXFLAGS = -ffreestanding -fvisibility=hidden --target=wasm32 -mbulk-memory -nostdlib -Wl,--export-dynamic,--export=__wasm_call_ctors
CXXFLAGS += -std=c++17 -W -Wall -O3 -ffast-math -fno-exceptions -fno-rtti -I. -I$(DSP)

all: spectrum.wasm

spectrum.wasm: spectrum.cc spectrum.hh quirks.hh
	clang++ $(CXXFLAGS) -o spectrum.wasm spectrum.cc

