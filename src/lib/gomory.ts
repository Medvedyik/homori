import Fraction from 'fraction.js';
import {
  F0,
  F1,
  cloneF,
  cmpF,
  fracPart,
  fracToTex,
  isInt,
  isNeg,
  isPos,
  isZero,
  negF,
} from './fractions';
import { linearCombinationTex } from './tex';
import { MAX_ITER, M_ROWS, N_VARS } from './defaults';

export { MAX_ITER, M_ROWS, N_VARS };

export type StepKind = 'primal' | 'dual' | 'cut' | 'continuous-optimal' | 'final' | 'error';

export interface PivotInfo {
  row: number;
  col: number;
  kind: 'primal' | 'dual';
}

export interface TableSnapshot {
  /** Column index of the basic variable in each row. */
  basis: number[];
  cB: Fraction[];
  b: Fraction[];
  /** Tableau coefficients: rows × cols (cols grow as Gomory cuts are added). */
  a: Fraction[][];
  cols: number;
}

export interface Iteration {
  table: TableSnapshot;
  delta: Fraction[];
  F: Fraction;
  pivot: PivotInfo | null;
  /** Explanation paragraphs (plain text with \( \)-wrapped LaTeX fragments). */
  paragraphs: string[];
  kinds: StepKind[];
}

export type SolveStatus = 'ok' | 'no-basis' | 'unbounded' | 'infeasible' | 'cycle' | 'internal';

export interface Answer {
  x: Fraction[];
  F: Fraction;
  xTex: string;
  fTex: string;
}

export interface SolveResult {
  status: SolveStatus;
  errorMessage: string | null;
  iterations: Iteration[];
  answer: Answer | null;
}

const colTex = (col: number): string => `A_{${col + 1}}`;
const varTex = (col: number): string => `x_{${col + 1}}`;
const deltaTex = (col: number): string => `\\Delta_{${col + 1}}`;

/**
 * Step 1: find the initial basis — a triple of columns of A forming an identity
 * submatrix (standard unit vectors with sign +1). Returns basis[r] = column index
 * of the variable basic in row r, or null if no such triple exists.
 */
function findInitialBasis(A: Fraction[][]): number[] | null {
  // For each column, determine which unit vector e_i it is (or -1).
  const unitRowOf: number[] = [];
  for (let j = 0; j < N_VARS; j++) {
    let found = -1;
    for (let i = 0; i < M_ROWS && found < 0; i++) {
      let ok = true;
      for (let r = 0; r < M_ROWS; r++) {
        if (cmpF(A[r][j], r === i ? F1 : F0) !== 0) {
          ok = false;
          break;
        }
      }
      if (ok) found = i;
    }
    unitRowOf.push(found);
  }
  // Enumerate all C(5,3) triples in lexicographic order; pick the first covering rows {0,1,2}.
  for (let j1 = 0; j1 < N_VARS; j1++) {
    for (let j2 = j1 + 1; j2 < N_VARS; j2++) {
      for (let j3 = j2 + 1; j3 < N_VARS; j3++) {
        const triple = [j1, j2, j3];
        const rows = triple.map((j) => unitRowOf[j]);
        const sorted = [...rows].sort((p, q) => p - q);
        if (sorted[0] === 0 && sorted[1] === 1 && sorted[2] === 2) {
          const basis: number[] = [0, 0, 0];
          triple.forEach((j, idx) => {
            basis[rows[idx]] = j;
          });
          return basis;
        }
      }
    }
  }
  return null;
}

function buildAnswer(x: Fraction[], c: Fraction[]): Answer {
  const F = c.reduce((acc, cj, j) => acc.add(cj.mul(x[j])), new Fraction(0));
  const xInner = x.map((v) => fracToTex(v)).join(';\\; ');
  const xTex = `X^{*} = \\left(${xInner}\\right)`;
  const terms: string[] = [];
  c.forEach((cj, j) => {
    const neg = isNeg(cj);
    const absC = neg ? negF(cj) : cj;
    const term = `${fracToTex(absC)} \\cdot ${fracToTex(x[j])}`;
    terms.push(j === 0 ? (neg ? `-${term}` : term) : neg ? ` - ${term}` : ` + ${term}`);
  });
  const fTex = `F_{\\max} = ${terms.join('')} = ${fracToTex(F)}`;
  return { x, F, xTex, fTex };
}

/**
 * Full Gomory method with exact rational arithmetic (fraction.js):
 *   max c·x  at  Ax = b,  x ≥ 0,  x integer.
 * Primal simplex (maximization), dual simplex for negative RHS,
 * Gomory fractional cuts until all original variables are integer.
 */
export function solveGomory(A: Fraction[][], b: Fraction[], c: Fraction[]): SolveResult {
  const initialBasis = findInitialBasis(A);
  if (!initialBasis) {
    return {
      status: 'no-basis',
      errorMessage:
        'Начальный базис не найден: в матрице A нет тройки столбцов, образующих единичную подматрицу (столбцы — стандартные орты со знаком +1). Проверьте коэффициенты матрицы A.',
      iterations: [],
      answer: null,
    };
  }

  // Mutable tableau state (deep-cloned from the inputs).
  let a: Fraction[][] = A.map((row) => row.map(cloneF));
  let basis: number[] = [...initialBasis];
  let cols = N_VARS;
  let bcol: Fraction[] = b.map(cloneF);
  const costOf = (j: number): Fraction => (j < N_VARS ? cloneF(c[j]) : new Fraction(0));
  let cB: Fraction[] = basis.map(costOf);

  /** Δ_j = Σ c_баз·a_ij − c_j (exact, includes cut columns whose cost is 0). */
  const computeDelta = (): Fraction[] => {
    const out: Fraction[] = [];
    for (let j = 0; j < cols; j++) {
      let sum = new Fraction(0);
      for (let i = 0; i < a.length; i++) sum = sum.add(cB[i].mul(a[i][j]));
      out.push(sum.sub(costOf(j)));
    }
    return out;
  };

  const computeF = (): Fraction => {
    let sum = new Fraction(0);
    for (let i = 0; i < a.length; i++) sum = sum.add(cB[i].mul(bcol[i]));
    return sum;
  };

  const iterations: Iteration[] = [];
  let ops = 0;
  // Paragraphs of a freshly applied cut that must be shown on the NEXT snapshot.
  let pendingCutParagraphs: string[] | null = null;

  const pushIteration = (pivot: PivotInfo | null, paragraphs: string[], kinds: StepKind[]): void => {
    const finalParagraphs = pendingCutParagraphs ? [...pendingCutParagraphs, ...paragraphs] : paragraphs;
    const finalKinds: StepKind[] = pendingCutParagraphs ? ['cut', ...kinds] : kinds;
    pendingCutParagraphs = null;
    iterations.push({
      table: {
        basis: [...basis],
        cB: cB.map(cloneF),
        b: bcol.map(cloneF),
        a: a.map((row) => row.map(cloneF)),
        cols,
      },
      delta: computeDelta(),
      F: computeF(),
      pivot,
      paragraphs: finalParagraphs,
      kinds: finalKinds,
    });
  };

  /** Rectangle-rule pivot: row r, column k (all exact). */
  const doPivot = (r: number, k: number): void => {
    const p = a[r][k];
    a[r] = a[r].map((f) => f.div(p));
    bcol[r] = bcol[r].div(p);
    for (let i = 0; i < a.length; i++) {
      if (i === r) continue;
      const factor = a[i][k];
      if (isZero(factor)) continue;
      a[i] = a[i].map((f, j) => f.sub(factor.mul(a[r][j])));
      bcol[i] = bcol[i].sub(factor.mul(bcol[r]));
    }
    basis[r] = k;
    cB[r] = costOf(k);
  };

  let status: SolveStatus = 'ok';
  let errorMessage: string | null = null;
  let answer: Answer | null = null;

  for (;;) {
    // Guard: iteration limit (possible cycling) — stop and show the current state.
    if (ops > MAX_ITER) {
      pushIteration(
        null,
        [
          `Превышен лимит итераций (${MAX_ITER}) — возможно зацикливание. Ниже показано текущее состояние таблицы.`,
        ],
        ['error'],
      );
      status = 'cycle';
      errorMessage = `Возможно зацикливание: превышен лимит итераций (${MAX_ITER}). Решение остановлено, показано текущее состояние.`;
      break;
    }

    const delta = computeDelta();

    // ---------- Dual simplex branch: exists b_i < 0 ----------
    let negRow = -1;
    for (let i = 0; i < a.length; i++) {
      if (isNeg(bcol[i]) && (negRow < 0 || cmpF(bcol[i], bcol[negRow]) < 0)) negRow = i;
    }
    if (negRow >= 0) {
      // Pivot column: min |Δ_j / a_rj| over a_rj < 0 (ties → smaller index).
      let pivCol = -1;
      let best: Fraction | null = null;
      for (let j = 0; j < cols; j++) {
        if (!isNeg(a[negRow][j])) continue;
        const absRatio = delta[j].div(a[negRow][j]).abs();
        if (!best || cmpF(absRatio, best) < 0) {
          best = absRatio;
          pivCol = j;
        }
      }
      if (pivCol < 0) {
        // No negative entries in the pivot row → infeasible.
        pushIteration(
          null,
          [
            `Свободный член отрицателен, используем двойственный симплекс-метод. Разрешающая строка — \\(${colTex(basis[negRow])}\\). В этой строке нет отрицательных элементов — решение не найдено, задача несовместна.`,
          ],
          ['dual', 'error'],
        );
        status = 'infeasible';
        errorMessage =
          'Решение не найдено: задача несовместна (в разрешающей строке нет отрицательных элементов, двойственный симплекс-метод не может продолжить решение).';
        break;
      }
      pushIteration(
        { row: negRow, col: pivCol, kind: 'dual' },
        [
          `Свободный член отрицателен, используем двойственный симплекс-метод. Разрешающая строка — \\(${colTex(basis[negRow])}\\). Разрешающий столбец — \\(${colTex(pivCol)}\\). Разрешающий элемент \\(${fracToTex(a[negRow][pivCol])}\\).`,
        ],
        ['dual'],
      );
      doPivot(negRow, pivCol);
      ops++;
      continue;
    }

    // ---------- Primal simplex branch: exists Δ_j < 0 ----------
    let pivCol = -1;
    for (let j = 0; j < cols; j++) {
      if (isNeg(delta[j]) && (pivCol < 0 || cmpF(delta[j], delta[pivCol]) < 0)) pivCol = j;
    }
    if (pivCol >= 0) {
      // Pivot row: min b_i / a_ij over a_ij > 0 (ties → smaller index).
      let pivRow = -1;
      let best: Fraction | null = null;
      for (let i = 0; i < a.length; i++) {
        if (!isPos(a[i][pivCol])) continue;
        const ratio = bcol[i].div(a[i][pivCol]);
        if (!best || cmpF(ratio, best) < 0) {
          best = ratio;
          pivRow = i;
        }
      }
      if (pivRow < 0) {
        // No positive entries in the pivot column → unbounded.
        pushIteration(
          null,
          [
            `Оценка \\(${deltaTex(pivCol)} < 0\\), но в столбце \\(${colTex(pivCol)}\\) нет положительных элементов — задача не ограничена сверху.`,
          ],
          ['primal', 'error'],
        );
        status = 'unbounded';
        errorMessage = 'Задача не ограничена сверху: оптимального плана не существует.';
        break;
      }
      pushIteration(
        { row: pivRow, col: pivCol, kind: 'primal' },
        [
          `Оценка \\(${deltaTex(pivCol)} < 0\\), план не оптимален. Ведущий столбец — \\(${colTex(pivCol)}\\). Ведущая строка — \\(${colTex(basis[pivRow])}\\). Разрешающий элемент \\(${fracToTex(a[pivRow][pivCol])}\\). Выводим \\(${varTex(basis[pivRow])}\\) из базиса.`,
        ],
        ['primal'],
      );
      doPivot(pivRow, pivCol);
      ops++;
      continue;
    }

    // ---------- Optimal for the continuous problem ----------
    const x: Fraction[] = [];
    for (let j = 0; j < N_VARS; j++) {
      const row = basis.indexOf(j);
      x.push(row >= 0 ? cloneF(bcol[row]) : new Fraction(0));
    }
    if (x.every(isInt)) {
      pushIteration(
        null,
        [
          'Все \\(\\Delta_j \\ge 0\\), план оптимален. Все исходные переменные приняли целочисленные значения. Отсечения больше не требуются.',
        ],
        ['final'],
      );
      answer = buildAnswer(x, c);
      status = 'ok';
      break;
    }

    // ---------- Gomory fractional cut ----------
    // Row with max fractional part f_i0 = b_i − ⌊b_i⌋ (ties → smaller index).
    let cutRow = -1;
    let maxFrac: Fraction | null = null;
    for (let i = 0; i < a.length; i++) {
      const f = fracPart(bcol[i]);
      if (!maxFrac || cmpF(f, maxFrac) > 0) {
        maxFrac = f;
        cutRow = i;
      }
    }
    if (cutRow < 0 || !maxFrac || isZero(maxFrac)) {
      pushIteration(
        null,
        ['Внутренняя ошибка: план нецелочислен, но строка с дробным свободным членом не найдена.'],
        ['error'],
      );
      status = 'internal';
      errorMessage = 'Внутренняя ошибка алгоритма: не найдена строка с дробным свободным членом.';
      break;
    }

    const xList = x.map((v, j) => `\\(${varTex(j)} = ${fracToTex(v)}\\)`).join(', ');
    pushIteration(
      null,
      [
        `Все \\(\\Delta_j \\ge 0\\). Достигнут оптимальный план для непрерывной задачи: ${xList}. Так как \\(${varTex(basis[cutRow])} = ${fracToTex(bcol[cutRow])}\\) — дробное, переходим к методу Гомори.`,
      ],
      ['continuous-optimal'],
    );

    // Build the cut explanation BEFORE mutating the tableau.
    const oldCols = cols;
    const newVarCol = oldCols; // zero-based column id of the new slack variable

    // Row equation: x_{B_r} + Σ a_rj·x_j = b_r (non-zero terms).
    const rowTerms: { coeff: Fraction; col: number }[] = [{ coeff: new Fraction(1), col: basis[cutRow] }];
    for (let j = 0; j < oldCols; j++) {
      if (j === basis[cutRow]) continue;
      if (!isZero(a[cutRow][j])) rowTerms.push({ coeff: cloneF(a[cutRow][j]), col: j });
    }
    const rowEq = `${linearCombinationTex(rowTerms)} = ${fracToTex(bcol[cutRow])}`;

    // Proper cut: −Σ f_ij·x_j + x_new = −f_i0, where f_ij = a_ij − ⌊a_ij⌋ ∈ [0, 1).
    const cutTerms: { coeff: Fraction; col: number }[] = [];
    for (let j = 0; j < oldCols; j++) {
      const coeff = negF(fracPart(a[cutRow][j]));
      if (!isZero(coeff)) cutTerms.push({ coeff, col: j });
    }
    const cutEq = `${linearCombinationTex(cutTerms, newVarCol)} = ${fracToTex(negF(fracPart(bcol[cutRow])))}`;

    pendingCutParagraphs = [
      `Возьмём строку \\(${varTex(basis[cutRow])}\\): \\(${rowEq}\\). Правильное отсечение: \\(${cutEq}\\).`,
    ];

    // Apply the cut: append the new row (−f_ij) and the new unit column (x_new basic, cost 0).
    for (let i = 0; i < a.length; i++) a[i].push(new Fraction(0));
    const newRow: Fraction[] = [];
    for (let j = 0; j < oldCols; j++) newRow.push(negF(fracPart(a[cutRow][j])));
    a.push(newRow);
    a[a.length - 1].push(new Fraction(1));
    bcol.push(negF(fracPart(bcol[cutRow])));
    basis.push(newVarCol);
    cB.push(new Fraction(0));
    cols++;
    ops++;
    // The next loop iteration runs the dual simplex on the negative RHS of the cut row.
  }

  return { status, errorMessage, iterations, answer };
}
