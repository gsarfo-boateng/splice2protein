package org.splice2protein.structure;

/**
 * Minimum RMSD between two equally sized, index-matched point sets after optimal
 * rigid-body superposition (Horn's quaternion method; dependency-free).
 *
 * RMSD^2 = (G_a + G_b - 2 * lambda_max) / n, where G are the centred inner products and
 * lambda_max is the largest eigenvalue of Horn's symmetric 4x4 key matrix.
 */
public final class Superposition {
    private Superposition() {}

    public static double rmsd(double[][] a, double[][] b) {
        int n = a.length;
        if (n == 0 || n != b.length) throw new IllegalArgumentException("point sets must be non-empty and equal in size");

        double[] ca = centroid(a);
        double[] cb = centroid(b);

        double ga = 0, gb = 0;
        double sxx = 0, sxy = 0, sxz = 0, syx = 0, syy = 0, syz = 0, szx = 0, szy = 0, szz = 0;
        for (int i = 0; i < n; i++) {
            double ax = a[i][0] - ca[0], ay = a[i][1] - ca[1], az = a[i][2] - ca[2];
            double bx = b[i][0] - cb[0], by = b[i][1] - cb[1], bz = b[i][2] - cb[2];
            ga += ax * ax + ay * ay + az * az;
            gb += bx * bx + by * by + bz * bz;
            sxx += ax * bx; sxy += ax * by; sxz += ax * bz;
            syx += ay * bx; syy += ay * by; syz += ay * bz;
            szx += az * bx; szy += az * by; szz += az * bz;
        }

        double[][] k = {
                {sxx + syy + szz, syz - szy, szx - sxz, sxy - syx},
                {syz - szy, sxx - syy - szz, sxy + syx, szx + sxz},
                {szx - sxz, sxy + syx, -sxx + syy - szz, syz + szy},
                {sxy - syx, szx + sxz, syz + szy, -sxx - syy + szz}
        };
        double lambda = largestEigenvalue(k);
        double msd = (ga + gb - 2.0 * lambda) / n;
        return Math.sqrt(Math.max(0.0, msd));
    }

    private static double[] centroid(double[][] p) {
        double[] c = new double[3];
        for (double[] x : p) {
            c[0] += x[0];
            c[1] += x[1];
            c[2] += x[2];
        }
        c[0] /= p.length;
        c[1] /= p.length;
        c[2] /= p.length;
        return c;
    }

    /** Largest eigenvalue of a symmetric 4x4 matrix by cyclic Jacobi rotations. */
    static double largestEigenvalue(double[][] m) {
        double[][] a = new double[4][4];
        for (int i = 0; i < 4; i++) a[i] = m[i].clone();

        for (int sweep = 0; sweep < 100; sweep++) {
            double off = 0;
            for (int p = 0; p < 4; p++) for (int q = p + 1; q < 4; q++) off += a[p][q] * a[p][q];
            if (off < 1e-24) break;

            for (int p = 0; p < 4; p++) {
                for (int q = p + 1; q < 4; q++) {
                    if (Math.abs(a[p][q]) < 1e-300) continue;
                    double theta = (a[q][q] - a[p][p]) / (2 * a[p][q]);
                    double t = Math.signum(theta) / (Math.abs(theta) + Math.sqrt(theta * theta + 1));
                    if (theta == 0) t = 1;
                    double c = 1 / Math.sqrt(t * t + 1);
                    double s = t * c;
                    for (int r = 0; r < 4; r++) {
                        double arp = a[r][p], arq = a[r][q];
                        a[r][p] = c * arp - s * arq;
                        a[r][q] = s * arp + c * arq;
                    }
                    for (int r = 0; r < 4; r++) {
                        double apr = a[p][r], aqr = a[q][r];
                        a[p][r] = c * apr - s * aqr;
                        a[q][r] = s * apr + c * aqr;
                    }
                }
            }
        }
        double max = a[0][0];
        for (int i = 1; i < 4; i++) max = Math.max(max, a[i][i]);
        return max;
    }
}
