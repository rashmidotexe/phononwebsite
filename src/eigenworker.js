/*
One worker of the eigenvalue pool (eigenpool.js):

    { id, size, re, im, weights } -> { id, type: 'values', values, weights }
                                     { id, type: 'error', message } on failure
*/
import { solvePacked } from './eigenpool.js';

self.onmessage = async (event) => {
    let message = event.data;
    try {
        let result = await solvePacked({ re: message.re, im: message.im }, message.size, message.weights);
        self.postMessage({ id: message.id, type: 'values', values: result.values, weights: result.weights });
    } catch (error) {
        self.postMessage({ id: message.id, type: 'error', message: error && error.message ? error.message : String(error) });
    }
};
