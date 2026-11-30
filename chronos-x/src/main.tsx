import {StrictMode} from 'react';
import {createRoot} from 'react-dom/client';
import {Theme} from '@astryxdesign/core/theme';
import '@astryxdesign/core/reset.css';
import '@astryxdesign/core/astryx.css';
import {themes,defaultThemeSlug} from './astryx-themes.js';
import 'katex/dist/katex.min.css';
import './workspace.css';
import App from './App';

createRoot(document.getElementById('root')!).render(
 <StrictMode><Theme theme={themes[defaultThemeSlug]} mode="dark"><App/></Theme></StrictMode>,
);
