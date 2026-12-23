/*
spectrum - what the WebAssembly module exports to the web page
Copyright 2026 Ahmet Inan <xdsopl@gmail.com>
*/

#pragma once

#define EXPORT extern "C" __attribute__((visibility("default")))

EXPORT void _start();
EXPORT void change_rate(int rate);
EXPORT void process_input(int count);
EXPORT void change_cqt(int on);
EXPORT void change_log_power(int on);
EXPORT void change_normalize(int on);
EXPORT void change_colors(int scheme);
EXPORT void change_range(int dB);
EXPORT void change_dark(int on);
EXPORT float row_frequency(int row);
EXPORT int image_width();
EXPORT int image_height();
EXPORT int *image_pointer();
EXPORT int image_column();
EXPORT int input_length();
EXPORT float *input_pointer();
EXPORT int hop_length();
