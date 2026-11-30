import type { ComponentProps } from 'react';
import type { Theme } from '@astryxdesign/core/theme';
export const defaultThemeSlug: 'chronos-x';
export const themes: Record<typeof defaultThemeSlug, NonNullable<ComponentProps<typeof Theme>['theme']>>;
