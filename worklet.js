/*
spectrum - the audio worklet: passes the samples, mixed to mono, to the page
Written in 2026 by <Ahmet Inan> <xdsopl@googlemail.com>
To the extent possible under law, the author(s) have dedicated all copyright and related and neighboring rights to this software to the public domain worldwide. This software is distributed without any warranty.
You should have received a copy of the CC0 Public Domain Dedication along with this software. If not, see <http://creativecommons.org/publicdomain/zero/1.0/>.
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
