/*
spectrum - quick an dirty spectrum analyzer
Copyright 2012 Ahmet Inan <xdsopl@gmail.com>
*/

#include "trans.h"

void free_trans(struct trans *trans)
{
	trans->free(trans);
}

void slide_trans(struct trans *trans, float *in, int N)
{
	trans->slide(trans, in, N);
}

void get_trans(struct trans *trans, float *out)
{
	trans->get(trans, out);
}

