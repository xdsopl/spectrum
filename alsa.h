/*
spectrum - quick an dirty spectrum analyzer
Copyright 2012 Ahmet Inan <xdsopl@gmail.com>
*/


#ifndef ALSA_H
#define ALSA_H
#include "pcm.h"
int open_alsa_read(struct pcm **, char *);
int open_alsa_write(struct pcm **, char *, int, int, float);
#endif

