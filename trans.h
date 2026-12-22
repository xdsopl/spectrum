/*
spectrum - quick an dirty spectrum analyzer
Copyright 2012 Ahmet Inan <xdsopl@gmail.com>
*/


#ifndef TRANS_H
#define TRANS_H

struct trans {
	void (*free)(struct trans *);
	void (*slide)(struct trans *, float *, int);
	void (*get)(struct trans *, float *);
	void *data;
};

void free_trans(struct trans *);
void slide_trans(struct trans *, float *, int);
void get_trans(struct trans *, float *);
struct trans *create_stft(int);
struct trans *create_cqt(int, float, float, float);

#endif

