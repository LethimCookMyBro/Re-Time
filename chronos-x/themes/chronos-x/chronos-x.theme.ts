// The chronos-x theme. `astryx experimental theme editor` wrote this file once and never changes it again.
// The checked settings live in chronos-x.settings.json and the generated chronos-x.settings.ts;
// change them with `astryx experimental theme editor set chronos-x ...`. Add your own changes below: they win over the settings.
import {defineTheme} from '@astryxdesign/core/theme';
import {chronosXSettings} from './chronos-x.settings';

export const chronosXTheme = defineTheme({
  extends: chronosXSettings,
  name: 'chronos-x',
  tokens: {
    '--color-background-body': ['#f2f4f3', '#101314'],
    '--color-background-surface': ['#ffffff', '#171b1d'],
    '--color-background-card': ['#ffffff', '#1b2022'],
    '--color-border': ['#cdd2cf', '#30383c'],
    '--color-border-emphasized': ['#a5adaa', '#4b585d'],
    '--color-text-primary': ['#10201c', '#e9eeeb'],
    '--color-text-secondary': ['#445550', '#a8b4b0'],
    '--color-accent': ['#166d58', '#80d5bd'],
    '--color-on-accent': ['#ffffff', '#081410'],
    '--color-text-accent': ['#176750', '#9ce6d1'],
  },
});
