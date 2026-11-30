/** Fixed problem dimensionality (values are arbitrary). */
export const N_VARS = 5;
export const M_ROWS = 3;

/** Default inputs — used only for pre-filling the form fields. */
export const DEFAULT_A_STR: string[][] = [
  ['5', '1', '1', '0', '0'],
  ['-5', '10', '0', '1', '0'],
  ['-15', '5', '0', '0', '1'],
];
export const DEFAULT_B_STR: string[] = ['48', '84', '12'];
export const DEFAULT_C_STR: string[] = ['7', '1', '0', '1', '4'];

/** Safety limit: max number of pivots / cuts before declaring a possible cycle. */
export const MAX_ITER = 200;
