// Fused silica at 20 °C. I. H. Malitson, JOSA 55, 1205–1209 (1965).
// https://doi.org/10.1364/JOSA.55.001205
// The published equation describes n; k=0 is the transparent-substrate approximation.
window.MATERIAL_DB = {
  SIO2: Array.from({length: 701}, (_, i) => {
    const nm = 210 + i * 5;
    const squared = (nm / 1000) ** 2;
    const n = Math.sqrt(1 +
      .6961663 * squared / (squared - .0684043 ** 2) +
      .4079426 * squared / (squared - .1162414 ** 2) +
      .8974794 * squared / (squared - 9.896161 ** 2));
    return [nm, n, 0];
  })
};
