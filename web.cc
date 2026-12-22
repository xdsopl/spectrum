/*
spectrum - the analyzer as a WebAssembly module for the web page
Written in 2026 by <Ahmet Inan> <xdsopl@googlemail.com>
To the extent possible under law, the author(s) have dedicated all copyright and related and neighboring rights to this software to the public domain worldwide. This software is distributed without any warranty.
You should have received a copy of the CC0 Public Domain Dedication along with this software. If not, see <http://creativecommons.org/publicdomain/zero/1.0/>.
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
#include "web.hh"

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
bool cqt_mode = true, log_power = true, normalize = false, rainbow = true;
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
// main lobe of the spectrum of its kernel, a Hamming windowed tone that is
// as long as its bin needs, from 120 Hz to half the rate, but at most
// CQT_SAMPLES long: below about 280 Hz at 48 kHz that limits the resolution,
// where cqt.c with its 65536 had none, but costs a quarter of the FFT.
static const int CQT_SAMPLES = HISTORY;
static const float CQT_MIN = 120.f;
DSP::FastFourierTransform<CQT_SAMPLES, cmplx, -1> cqt_fwd;
cmplx cqt_in[CQT_SAMPLES], cqt_out[CQT_SAMPLES];
static const int CQT_COEFFS = 1 << 18;
cmplx cqt_kern[CQT_COEFFS];
int cqt_first[HEIGHT], cqt_length[HEIGHT], cqt_offset[HEIGHT];
float cqt_ratio;

// the largest power of each of the last half second of columns, for normalizing
static const int PEAKS = 128;
float peaks[PEAKS];
int peak_pos, peak_count;

int lut_rainbow[1024], lut_gray[1024];

// for x > 0
static float pow(float x, float y)
{
	return DSP::exp10(y * 0.30102999566398119521f * DSP::log2(x));
}

static float decibel(float power)
{
	return 3.0102999566398119521f * DSP::log2(max(power, 1e-12f));
}

// as in spectrum.c: the gamma of sRGB, and a rainbow that also gets darker
// towards the bottom, or gray
static float srgb(float v)
{
	v = min(max(v, 0.f), 1.f);
	return v <= 0.04045f / 12.92f ? v * 12.92f : 1.055f * pow(v, 1.f / 2.4f) - 0.055f;
}

static int rgb(float r, float g, float b)
{
	int R = nearbyint(255.f * srgb(r)), G = nearbyint(255.f * srgb(g)), B = nearbyint(255.f * srgb(b));
	return 0xff000000 | (B << 16) | (G << 8) | R;
}

static void make_luts()
{
	for (int i = 0; i < 1024; ++i) {
		float v = i / 1023.f;
		float r = v * min(max(4.f * v - 2.f, 0.f), 1.f);
		float g = v * min(max(1.f - 4.f * abs(v - .5f), 0.f), 1.f);
		float b = v * min(max(2.f - 4.f * v, 0.f), 1.f);
		lut_rainbow[i] = rgb(r, g, b);
		lut_gray[i] = rgb(v, v, v);
	}
}

static void make_cqt()
{
	static cmplx kern_in[CQT_SAMPLES], kern_out[CQT_SAMPLES];
	DSP::Hamming<float> hamming;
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
			sum += hamming(n, N);
		for (int n = 0; n < N; ++n) {
			float phase = DSP::Const<float>::TwoPi() * n * fn / rate;
			// the phase as a whole number of turns and the rest, so it stays exact
			phase -= DSP::Const<float>::TwoPi() * nearbyint(phase / DSP::Const<float>::TwoPi());
			kern_in[CQT_SAMPLES / 2 - (N - 1) / 2 + n] = hamming(n, N) / sum * cmplx(DSP::cos(phase), DSP::sin(phase));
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
	peaks[peak_pos] = peak;
	peak_pos = (peak_pos + 1) % PEAKS;
	peak_count = min(peak_count + 1, PEAKS);
	float scale = 1.f;
	if (normalize) {
		float most = 0.f;
		for (int i = 0; i < peak_count; ++i)
			most = max(most, peaks[i]);
		scale = most > 0.f ? 1.f / most : 1.f;
	}
	const int *lut = rainbow ? lut_rainbow : lut_gray;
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
		pixels[i] = lut_rainbow[0];
	column = 0;
	peak_count = 0;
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
void change_rainbow(int on) { rainbow = on; }
void change_range(int dB) { range = max(dB, 10); }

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
	make_luts();
	change_rate(48000);
}
