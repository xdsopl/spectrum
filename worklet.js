/*
spectrum - the audio worklet: passes the samples, mixed to mono, to the page
Copyright 2026 Ahmet Inan <xdsopl@gmail.com>
*/

class Tap extends AudioWorkletProcessor {
	constructor() {
		super();
		this.buffer = new Float32Array(1024);
		this.pos = 0;
	}
	process(inputs) {
		const channels = inputs[0];
		if (!channels || !channels.length)
			return true;
		const length = channels[0].length, scale = 1 / channels.length;
		for (let i = 0; i < length; ++i) {
			let sum = 0;
			for (const channel of channels)
				sum += channel[i];
			this.buffer[this.pos++] = scale * sum;
			if (this.pos == this.buffer.length) {
				this.port.postMessage(this.buffer, [this.buffer.buffer]);
				this.buffer = new Float32Array(1024);
				this.pos = 0;
			}
		}
		return true;
	}
}

registerProcessor("tap", Tap);
