// GitHub Pages entry point: the model file sits next to index.html.
import { initBatchSentry } from './app';

const root = document.querySelector<HTMLElement>('[data-sp]');
if (root) initBatchSentry(root, { modelUrl: './pair_model_pilot.json' });
