/*
spectrum - quick an dirty spectrum analyzer
Copyright 2012 Ahmet Inan <xdsopl@gmail.com>
*/


#ifndef PCM_H
#define PCM_H

struct pcm {
	void (*close)(struct pcm *);
	void (*info)(struct pcm *);
	int (*rate)(struct pcm *);
	int (*channels)(struct pcm *);
	int (*rw)(struct pcm *, short *, int);
	void *data;
};

void close_pcm(struct pcm *);
void info_pcm(struct pcm *);
int rate_pcm(struct pcm *);
int channels_pcm(struct pcm *);
int read_pcm(struct pcm *, short *, int);
int write_pcm(struct pcm *, short *, int);
int open_pcm_read(struct pcm **, char *);
int open_pcm_write(struct pcm **, char *, int, int, float);

#endif

