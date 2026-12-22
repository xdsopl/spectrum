/*
spectrum - the few things a freestanding WebAssembly build needs
Written in 2026 by <Ahmet Inan> <xdsopl@googlemail.com>
To the extent possible under law, the author(s) have dedicated all copyright and related and neighboring rights to this software to the public domain worldwide. This software is distributed without any warranty.
You should have received a copy of the CC0 Public Domain Dedication along with this software. If not, see <http://creativecommons.org/publicdomain/zero/1.0/>.
*/

#pragma once

static inline float sqrt(float a) { return __builtin_sqrtf(a); }
namespace DSP { using ::sqrt; }

static constexpr int abs(int a) { return a < 0 ? -a : a; }
static inline float abs(float a) { return __builtin_fabsf(a); }
namespace DSP { using ::abs; }

static constexpr int min(int a, int b) { return a < b ? a : b; }
static inline float min(float a, float b) { return __builtin_fminf(a, b); }
namespace DSP { using ::min; }

static constexpr int max(int a, int b) { return a > b ? a : b; }
static inline float max(float a, float b) { return __builtin_fmaxf(a, b); }
namespace DSP { using ::max; }

static inline float nearbyint(float a) { return __builtin_nearbyintf(a); }
namespace DSP { using ::nearbyint; }

#define assert(expr) do {} while (0)
