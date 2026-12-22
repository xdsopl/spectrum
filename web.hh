/*
spectrum - what the WebAssembly module exports to the web page
Written in 2026 by <Ahmet Inan> <xdsopl@googlemail.com>
To the extent possible under law, the author(s) have dedicated all copyright and related and neighboring rights to this software to the public domain worldwide. This software is distributed without any warranty.
You should have received a copy of the CC0 Public Domain Dedication along with this software. If not, see <http://creativecommons.org/publicdomain/zero/1.0/>.
*/

#pragma once

#define EXPORT extern "C" __attribute__((visibility("default")))

EXPORT void _start();
EXPORT void change_rate(int rate);
EXPORT void process_input(int count);
EXPORT void change_cqt(int on);
EXPORT void change_log_power(int on);
EXPORT void change_normalize(int on);
EXPORT void change_rainbow(int on);
EXPORT void change_range(int dB);
EXPORT float row_frequency(int row);
EXPORT int image_width();
EXPORT int image_height();
EXPORT int *image_pointer();
EXPORT int image_column();
EXPORT int input_length();
EXPORT float *input_pointer();
EXPORT int hop_length();
