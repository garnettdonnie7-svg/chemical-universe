// Site-wide constants: the source repository (error reports, contributing).
export const REPO = 'https://github.com/garnettdonnie7-svg/chemical-universe';

/** link that opens a new issue with the given template and the page location filled in */
export function reportHref(template: 'chemistry-error' | 'website-problem', location: string): string {
  return `${REPO}/issues/new?template=${template}.yml&location=${encodeURIComponent(location)}`;
}
