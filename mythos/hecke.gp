default(realprecision, 300);
th2(q) = 2*sum(n=0, 600, q^((2*n+1)^2/4.));   \\ q = exp(i pi tau); use q^(1/4) explicitly
lam(tau) = { my(q4 = exp(I*Pi*tau/4), q = q4^4, t2, t3);
  t2 = 2*sum(n=0, 400, q4^((2*n+1)^2)); t3 = 1 + 2*sum(n=1, 400, q^(n^2)); (t2/t3)^4 };
tauof(l) = I*agm(1, sqrt(1-l))/agm(1, sqrt(l));
logD(tau) = 24*log(abs(eta(tau,1))) + 6*log(imag(tau));
jl(y) = 256*(1-y+y^2)^3/(y^2*(1-y)^2);
\\ returns [P, list of taus]
branches(l, p) = { my(tau = tauof(l), ts, c = denominator(l), P, Q);
  ts = concat([p*tau], vector(p, k, (tau + 2*(k-1))/p));
  P = c^(p+1)*prod(i=1, #ts, 'y - lam(ts[i]));
  Q = round(real(P)); if (vecmax(abs(Vec(P - Q))) > 1e-50, error("rounding ", l, " ", p));
  [Q, ts, tau] };
\\ compensated cost: sum_w (v_w(diff) - [w|S](e-1)) log Nw / deg, itemised per prime
cost(P, l, p) = { my(fa = factor(P), S = factor(numerator(l)*denominator(l)*(denominator(l)-numerator(l)))[,1]~, tot = 0, items = List(), n = poldegree(P));
  my(pr = Set(concat(S, [p, 2])));
  for (k = 1, #pr, my(ell = pr[k], c = 0, loc = List());
    for (i = 1, #fa~, my(g = fa[i,1]); if (poldegree(g) == 1, listput(loc, [1,1]); next);
      my(nf = nfinit([g, pr]), dec = idealprimedec(nf, ell));
      c += valuation(nf.disc, ell);
      for (j = 1, #dec, listput(loc, [dec[j][3], dec[j][4]]); if (setsearch(Set(S), ell), my(ee = dec[j][3], ff = dec[j][4]); c -= (ee - 1)*ff)));
    listput(items, [ell, Vec(loc), c]); tot += c*log(ell));
  [tot/n, Vec(items)] };
hfin(P) = { my(fa = factor(P), s = 0);
  for (i = 1, #fa~, my(g = fa[i,1], ch);
    ch = charpoly(Mod(jl('y), g), 'z); ch = ch/content(ch)*1; ch = ch*denominator(content(ch));
    ch = ch/content(ch); s += fa[i,2]*log(abs(pollead(ch)))*1.);
  s/poldegree(P) };
kappa(P, l, p) = { my(r = polrootspadic(P, p, 8), out = List());
  for (i = 1, #r, listput(out, lift(Mod((l - r[i])/p, p)))); Vec(out) };
rep(l, p) = { my(B = branches(l, p), P = B[1], ts = B[2], tau = B[3], C, gF, typ, a = numerator(l), c = denominator(l), degs);
  typ = if ((a*c*(c-a)) % p == 0, "bad ", "good");
  C = cost(P, l, p); degs = apply(poldegree, factor(P)[,1]~);
  gF = (hfin(P) - log(denominator(jl(l))) - (vecsum(apply(logD, ts))/(p+1) - logD(tau)))/6;
  print("lam=", l, " p=", p, " [", typ, "] degs=", degs, "  F_p(lam,lam)=", factor(subst(P,'y,l)/c^(p+1)));
  print("   2hF gain=", precision(gF, 10), "  pred (p-1)/(p+1)log p=", precision((p-1)/(p+1)*log(p), 10), "  cost=", precision(C[1], 10), "  cost-gain=", precision(C[1]-gF, 10), "  lambda_p=", precision(log(p)/(p+1), 10));
  print("   local [prime,(e,f)s,excess]: ", C[2]);
  print("   kappa at Qp-roots: ", kappa(P, l, p)); };
