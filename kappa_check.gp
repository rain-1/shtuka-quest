\\ Independent verification using the full p-division polynomial and Hensel lifting.
\\ Output columns: p, input mod p^2, canonical lambda mod p^2 (-1 = supersingular).
default(parisizemax, 400000000);
checkbranch(v,p) = {
  my(l=Mod(v,p^2), E=ellinit([0,-1-l,0,l,0]), m=(p-1)/2);
  my(f=polrecip(elldivpol(E,p)), U, H, phi);
  f=lift(f/pollead(f));
  U=lift((Mod(1,p)*f)\x^m);
  if (polcoef(U,0)==0, print(p," ",v," -1"); return());
  H=polhensellift(f,[x^m,U],p,2)[1];
  phi=l^p*(subst(H,x,1)/(l^m*subst(H,x,1/l)))^4;
  print(p," ",v," ",lift(phi))
};
forprime(p=3,31, for(v=2,p-1, checkbranch(v,p); checkbranch(v+p,p)));
forprime(p=37,101, checkbranch(2,p); checkbranch(3+p,p));
