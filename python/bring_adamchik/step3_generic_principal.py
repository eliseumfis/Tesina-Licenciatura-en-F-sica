import sympy as sp

A4,A3,A2,A1,A0 = sp.symbols('A4 A3 A2 A1 A0')
alpha, beta = sp.symbols('alpha beta')

# Newton power sums for monic quintic x^5+A4x^4+A3x^3+A2x^2+A1x+A0 (verified step1)
S1 = -A4
S2 = -2*A3+A4**2
S3 = -3*A2+3*A3*A4-A4**3
S4 = -4*A1+4*A2*A4+2*A3**2-4*A3*A4**2+A4**4
S5 = -5*A0+5*A1*A4+5*A2*A3-5*A2*A4**2-5*A3**2*A4+5*A3*A4**3-A4**5

# quadratic Tschirnhaus: y = x^2+alpha x+beta.
# Need power sums of y_k in terms of power sums of x_k (Newton/multinomial expansion)
# S1(y) = sum(x_k^2+alpha x_k+beta) = S2 + alpha S1 + 5 beta
S1y = S2+alpha*S1+5*beta
print("S1(y) =", sp.expand(S1y), "\n  paper eq(13) [set S1(y)=0]: alpha*a4-5*beta+2*a3-a4^2=0 (with a4->A4,a3->A3)")
target13 = alpha*A4-5*beta+2*A3-A4**2
print("  match check:", sp.simplify(S1y-target13))

# S2(y) = sum (x_k^2+alpha x_k+beta)^2 = sum x_k^4 + alpha^2 x_k^2 + beta^2 + 2 alpha x_k^3 + 2 beta x_k^2 + 2 alpha beta x_k
S2y = S4 + alpha**2*S2 + 5*beta**2 + 2*alpha*S3 + 2*beta*S2 + 2*alpha*beta*S1
S2y = sp.expand(S2y)
print("\nS2(y) computed, comparing to paper eq(14):")
target14 = alpha**2*A3-10*beta**2+alpha*(3*A2-A3*A4)+2*A1-2*A2*A4+A3**2
print("  match check:", sp.simplify(S2y-target14))
