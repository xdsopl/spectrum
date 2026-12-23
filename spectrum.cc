/*
spectrum - the analyzer, a WebAssembly module for the web page
Copyright 2026 Ahmet Inan <xdsopl@gmail.com>
*/

#include "quirks.hh"
#include "complex.hh"
#include "fft.hh"
#include "window.hh"
#include "filter.hh"
#include "coeffs.hh"
#include "sincos.hh"
#include "log2.hh"
#include "exp.hh"
#include "spectrum.hh"

typedef DSP::Complex<float> cmplx;

// the picture: time from left to right, the newest column on the right,
// frequency from the bottom up, one row per bin
static const int WIDTH = 1024, HEIGHT = 512;
int pixels[WIDTH * HEIGHT];
int column;
// a column every HOP samples, so 1024 of them are about 5.5 s at 48 kHz
static const int HOP = 256;
static const int INPUT = 4096;
float input[INPUT];
// the last HISTORY samples, twice in a row, so any of them can be read in one piece
static const int HISTORY = 16384;
float history[2 * HISTORY];
int history_pos, hop_count;

float rate = 48000.f;
bool cqt_mode = true, log_power = true, normalize = false;
float range = 60.f;

// the filter bank of example4, as in webfm: a window over TAPS times BINS
// samples, Hann times a sinc with its cutoff one bin away, folded into BINS for
// each FFT. The bins are flat to half a bin off and nothing leaks past one and
// a half, where a plain window leaks everywhere. Real input, so the lower half
// of the 2 * HEIGHT bins are the HEIGHT rows, from DC up to just below half
// the rate. Normalized, so a tone of amplitude one gives a bin of 1/2.
static const int BINS = 2 * HEIGHT;
static const int TAPS = 3;
DSP::Hann<float> fb_hann;
DSP::LowPass2<float> fb_lowpass(1, BINS);
DSP::Coeffs<TAPS * BINS, float, true> fb_window(&fb_hann, &fb_lowpass);
DSP::FastFourierTransform<BINS, cmplx, -1> fb_fwd;
cmplx fb_folded[BINS], fb_out[BINS];

// the constant Q transform of Brown and Puckette, as in cqt.c: one FFT of
// the last CQT_SAMPLES samples, and for each row the products with the
// main lobe of the spectrum of its kernel, a Hann windowed tone that is
// as long as its bin needs, from 120 Hz to half the rate, but at most
// CQT_SAMPLES long: below about 280 Hz at 48 kHz that limits the resolution,
// where cqt.c with its 65536 had none, but costs a quarter of the FFT.
// Hann instead of the Hamming of cqt.c: lines as sharp, but where the kernels
// are cut short, Hamming leaks -44 dB into all rows, Hann only -62 dB.
static const int CQT_SAMPLES = HISTORY;
static const float CQT_MIN = 120.f;
DSP::FastFourierTransform<CQT_SAMPLES, cmplx, -1> cqt_fwd;
cmplx cqt_in[CQT_SAMPLES], cqt_out[CQT_SAMPLES];
static const int CQT_COEFFS = 1 << 18;
cmplx cqt_kern[CQT_COEFFS];
int cqt_first[HEIGHT], cqt_length[HEIGHT], cqt_offset[HEIGHT];
float cqt_ratio;

// for normalizing: the top follows the loudest bin at once when it gets
// louder, and slowly when quieter, about 20 dB in 3 seconds, so the picture
// is bright for any level without flickering on every beat
float top = 0.f, top_release = 1.f;


// for x > 0
static float pow(float x, float y)
{
	return DSP::exp10(y * 0.30102999566398119521f * DSP::log2(x));
}

static float decibel(float power)
{
	return 3.0102999566398119521f * DSP::log2(max(power, 1e-12f));
}

// Each color scheme is a function from v in [0, 1] to linear RGB and alpha,
// computed once into a table of 1024, so even an expensive one costs nothing
// while running. All fade in with their alpha, as the rainbow of webfm, so
// the quiet bins blend into the page, light or dark.
enum { RAINBOW, FIRE, CUBEHELIX, HEAT, GRAY, SCHEMES };
int scheme = RAINBOW;
int draw_color = 0x00ffffff;
int lut[1024];

static float clamp(float v)
{
	return min(max(v, 0.f), 1.f);
}

// the exact transfer function of sRGB, from linear light
static float srgb(float v)
{
	v = clamp(v);
	return v <= 0.0031308f ? 12.92f * v : 1.055f * pow(v, 1.f / 2.4f) - 0.055f;
}

static int rgba(float r, float g, float b, float a)
{
	int R = nearbyint(255.f * srgb(r)), G = nearbyint(255.f * srgb(g)), B = nearbyint(255.f * srgb(b)), A = nearbyint(255.f * clamp(a));
	return (A << 24) | (B << 16) | (G << 8) | R;
}

// from webfm
static int rainbow_color(float v)
{
	return rgba(4.f * v - 2.f, 1.f - 4.f * abs(v - .5f), 2.f - 4.f * v, 4.f * v);
}

// from OKLab of Bjorn Ottosson to linear sRGB
static void oklab_to_rgb(float L, float a, float b, float rgb[3])
{
	float l = L + 0.3963377774f * a + 0.2158037573f * b;
	float m = L - 0.1055613458f * a - 0.0638541728f * b;
	float s = L - 0.0894841775f * a - 1.2914855480f * b;
	l = l * l * l;
	m = m * m * m;
	s = s * s * s;
	rgb[0] = 4.0767416621f * l - 3.3077115913f * m + 0.2309699292f * s;
	rgb[1] = -1.2684380046f * l + 2.6097574011f * m - 0.3413193965f * s;
	rgb[2] = -0.0041960863f * l - 0.7034186147f * m + 1.7076147010f * s;
}

// lightness in even steps, perceived as such, the hue turning from violet
// through red and orange to yellow, and as much chroma as sRGB can show at
// that lightness and hue, found by bisection, of which nine tenths
static int fire_color(float v)
{
	float L = 0.12f + 0.85f * v;
	float h = DSP::Const<float>::TwoPi() * (280.f + 190.f * v) / 360.f;
	float ca = DSP::cos(h), sa = DSP::sin(h), rgb[3];
	float lo = 0.f, hi = 0.4f;
	for (int i = 0; i < 24; ++i) {
		float c = (lo + hi) / 2;
		oklab_to_rgb(L, c * ca, c * sa, rgb);
		bool inside = true;
		for (float x: rgb)
			inside = inside && x >= 0.f && x <= 1.f;
		(inside ? lo : hi) = c;
	}
	oklab_to_rgb(L, 0.9f * lo * ca, 0.9f * lo * sa, rgb);
	return rgba(rgb[0], rgb[1], rgb[2], 4.f * v);
}

// Dave Green, "A colour scheme for the display of astronomical intensity
// images", 2011: a helix around the diagonal of the RGB cube, so the
// brightness rises steadily, with start 0.5, -1.5 rotations and hue 1
static int cubehelix_color(float v)
{
	float phi = DSP::Const<float>::TwoPi() * (0.5f / 3.f + 1.f - 1.5f * v);
	float amp = v * (1.f - v) / 2.f;
	float c = DSP::cos(phi), s = DSP::sin(phi);
	float r = v + amp * (-0.14861f * c + 1.78277f * s);
	float g = v + amp * (-0.29227f * c - 0.90649f * s);
	float b = v + amp * (1.97294f * c);
	return rgba(r, g, b, 4.f * v);
}

// black, red, yellow, white
static int heat_color(float v)
{
	return rgba(3.f * v, 3.f * v - 1.f, 3.f * v - 2.f, 4.f * v);
}

// the color of the text, with the value as its alpha
static int gray_color(float v)
{
	return (int(nearbyint(255.f * clamp(v))) << 24) | draw_color;
}

static void make_lut()
{
	for (int i = 0; i < 1024; ++i) {
		float v = i / 1023.f;
		switch (scheme) {
		case FIRE: lut[i] = fire_color(v); break;
		case CUBEHELIX: lut[i] = cubehelix_color(v); break;
		case HEAT: lut[i] = heat_color(v); break;
		case GRAY: lut[i] = gray_color(v); break;
		default: lut[i] = rainbow_color(v);
		}
	}
}

static void make_cqt()
{
	static cmplx kern_in[CQT_SAMPLES], kern_out[CQT_SAMPLES];
	DSP::Hann<float> window;
	float f_max = rate / 2;
	cqt_ratio = pow(f_max / CQT_MIN, 1.f / (HEIGHT - 1));
	int offset = 0;
	for (int i = 0; i < HEIGHT; ++i) {
		for (int n = 0; n < CQT_SAMPLES; ++n)
			kern_in[n] = 0;
		float fn = CQT_MIN * pow(cqt_ratio, float(i));
		int N = min(float(CQT_SAMPLES - 1), rate / (fn * (cqt_ratio - 1.f)));
		N |= 1;
		float sum = 0.f;
		for (int n = 0; n < N; ++n)
			sum += window(n, N);
		for (int n = 0; n < N; ++n) {
			float phase = DSP::Const<float>::TwoPi() * n * fn / rate;
			// the phase as a whole number of turns and the rest, so it stays exact
			phase -= DSP::Const<float>::TwoPi() * nearbyint(phase / DSP::Const<float>::TwoPi());
			kern_in[CQT_SAMPLES / 2 - (N - 1) / 2 + n] = window(n, N) / sum * cmplx(DSP::cos(phase), DSP::sin(phase));
		}
		cqt_fwd(kern_out, kern_in);
		// the main lobe: from the peak down both sides as long as it falls
		int peak = 0;
		for (int n = 0; n < CQT_SAMPLES / 2; ++n)
			if (norm(kern_out[n]) > norm(kern_out[peak]))
				peak = n;
		int n0 = peak, n1 = peak;
		while (n0 > 0 && norm(kern_out[n0 - 1]) <= norm(kern_out[n0]))
			--n0;
		while (n1 < CQT_SAMPLES / 2 - 1 && norm(kern_out[n1 + 1]) <= norm(kern_out[n1]))
			++n1;
		int length = min(n1 - n0 + 1, CQT_COEFFS - offset);
		cqt_first[i] = n0;
		cqt_length[i] = length;
		cqt_offset[i] = offset;
		for (int n = 0; n < length; ++n)
			cqt_kern[offset + n] = conj(kern_out[n0 + n]) / float(CQT_SAMPLES);
		offset += length;
	}
}

// the power of each row, with 0 dB for a full scale tone
float power[HEIGHT];

static void transform()
{
	const float *x = history + history_pos;
	if (cqt_mode) {
		for (int n = 0; n < CQT_SAMPLES; ++n)
			cqt_in[n] = x[HISTORY - CQT_SAMPLES + n];
		cqt_fwd(cqt_out, cqt_in);
		for (int i = 0; i < HEIGHT; ++i) {
			cmplx sum = 0;
			const cmplx *k = cqt_kern + cqt_offset[i], *X = cqt_out + cqt_first[i];
			for (int n = 0; n < cqt_length[i]; ++n)
				sum += X[n] * k[n];
			power[i] = 4.f * norm(sum);
		}
	} else {
		for (int n = 0; n < BINS; ++n)
			fb_folded[n] = 0;
		const float *y = x + HISTORY - TAPS * BINS;
		for (int t = 0; t < TAPS; ++t)
			for (int n = 0; n < BINS; ++n)
				fb_folded[n] += fb_window(t * BINS + n) * y[t * BINS + n];
		fb_fwd(fb_out, fb_folded);
		for (int i = 0; i < HEIGHT; ++i)
			power[i] = 4.f * norm(fb_out[i]);
	}
}

static void draw_column()
{
	float peak = 0.f;
	for (int i = 0; i < HEIGHT; ++i)
		peak = max(peak, power[i]);
	top = max(peak, top * top_release);
	float scale = normalize && top > 1e-12f ? 1.f / top : 1.f;
	for (int i = 0; i < HEIGHT; ++i) {
		float p = scale * power[i];
		float v = log_power ? 1.f + min(max(decibel(p), -range), 0.f) / range : min(p, 1.f);
		pixels[WIDTH * (HEIGHT - 1 - i) + column] = lut[int(nearbyint(1023.f * v))];
	}
	column = (column + 1) % WIDTH;
}

void change_rate(int r)
{
	rate = r;
	make_cqt();
	for (int i = 0; i < WIDTH * HEIGHT; ++i)
		pixels[i] = 0;
	column = 0;
	top = 0.f;
	// 20 dB in 3 seconds of columns
	top_release = DSP::exp10(-2.f * HOP / (3.f * rate));
}

void process_input(int count)
{
	for (int i = 0; i < count && i < INPUT; ++i) {
		history[history_pos] = history[history_pos + HISTORY] = input[i];
		history_pos = (history_pos + 1) % HISTORY;
		if (++hop_count >= HOP) {
			hop_count = 0;
			transform();
			draw_column();
		}
	}
}

void change_cqt(int on) { cqt_mode = on; }
void change_log_power(int on) { log_power = on; }
void change_normalize(int on) { normalize = on; }
void change_colors(int s) { scheme = s >= 0 && s < SCHEMES ? s : RAINBOW; make_lut(); }
void change_range(int dB) { range = max(dB, 10); }
// the color of the text, white on a dark page or black on a light one, for gray
void change_dark(int on) { draw_color = on ? 0x00ffffff : 0x00000000; make_lut(); }

// the frequency of the middle of a row, from the bottom
float row_frequency(int row)
{
	if (cqt_mode)
		return CQT_MIN * pow(cqt_ratio, float(row));
	return rate * row / BINS;
}

int image_width() { return WIDTH; }
int image_height() { return HEIGHT; }
int *image_pointer() { return pixels; }
int image_column() { return column; }
int input_length() { return INPUT; }
float *input_pointer() { return input; }
int hop_length() { return HOP; }

void _start()
{
	make_lut();
	change_rate(48000);
}
