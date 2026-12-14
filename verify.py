"""Run with Python and SymPy. Exact checks; no floating-point optimization."""

from sympy import Matrix, Poly, Rational, Symbol, cancel, expand, factor, symbols


def check_three():
    param = Symbol('u')
    den = 1 + 2 * param**2
    mass = param**2 / den
    spread = param / den
    total = 1 - mass
    bound = Rational(1, 12) - mass**2
    small = (total - spread) / 3
    large = (total + 2 * spread) / 3
    assert cancel(large**2 + 2 * small**2 - Rational(1, 4) - bound) == 0
    left, right = Rational(761, 1000), Rational(763, 1000)
    for degree in (3, 4):
        residuals = [large**degree + 2 * small**degree - Rational(1, 2)**degree,
                     3 * Rational(1, 6)**degree - mass**degree]
        for branch, residual in enumerate(residuals):
            for sign in (-1, 1):
                numerator, denominator = cancel(bound + sign * residual).as_numer_denom()
                assert all(value >= 0 for value in Poly(denominator, param).all_coeffs())
                poly = Poly(numerator, param)
                expected = int((degree, branch, sign) == (3, 0, 1))
                assert poly.eval(0) > 0 and poly.count_roots(0, right) == expected
                if expected:
                    assert poly.eval(left) > 0 > poly.eval(right)
                    assert poly.as_expr() == -160*param**6 - 36*param**4 + 16*param**3 + 54*param**2 + 5
    endpoint = Rational(3, 4)*(total**2/3 - bound) - Rational(1, 16) - total**3/9 - bound
    numerator = cancel(endpoint).as_numer_denom()[0]
    assert numerator == 160*param**6 + 12*param**4 - 42*param**2 - 5
    assert numerator.subs(param, left) > 0


def check_large():
    split = Rational(488, 1000)
    assert 2 / Rational(96, 100) - 1 < (Rational(1, 4) - split**2)*100
    assert split**3*10 - Rational(1, 8) > 1
    count, small, square = symbols('m b Q')
    equation = (Rational(1, 2) - small)**2 / count + small**2 - square
    root = (Rational(1, 2) - (count*((count+1)*square - Rational(1, 4)))**Rational(1, 2))/(count+1)
    assert factor(equation.subs(small, root)) == 0


def low(expression, letter):
    poly = Poly(expand(expression), letter)
    return poly.nth(min(power for power, in poly.monoms()))


def check_determinant():
    rank = 3
    mass = Rational(1, 8)
    residuals = [rank*Rational(1, 2*rank)**degree - mass**degree for degree in (2, 3, 4)]
    level = residuals[0]
    margins = [mass, Rational(1, 6), level, 1]
    margins.extend(level + sign*value for value in residuals[1:] for sign in (-1, 1))
    cap = min(margins)
    assert margins.count(cap) == 1 and cap > 0
    margin, tau, rho, spectral = symbols('w tau rho Z')
    exponent = 2*rank + 3
    energy = (margin-cap)**2 + tau*(level-rho*margin) + tau**2*margin**(exponent+1)
    replacement = -((energy - tau**2*margin**(exponent+1)).diff(margin))/((exponent+1)*tau**2)
    matrix = Matrix.zeros(exponent)
    for col in range(exponent-1):
        matrix[col+1, col] = 1
    for row in range(exponent):
        matrix[row, -1] = expand(replacement).coeff(margin, row)
    determinant = cancel(matrix.charpoly(spectral).as_expr()).as_numer_denom()[0]
    recovered = Poly(low(low(determinant, tau), rho), spectral).monic()
    assert recovered.as_expr() == spectral - cap


if __name__ == '__main__':
    check_three()
    check_large()
    check_determinant()
    print('Rank-three signs, large-rank estimates and one-row margin matrix passed.')
