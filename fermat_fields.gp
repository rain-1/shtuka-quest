\\ Run with gp -q fermat_fields.gp. Select the real embedding with both coordinates positive.
default(parisizemax, 1000000000);
default(realprecision, 140);
radpoly(q,n) = {
  my(f=factor(q), A=1);
  for(i=1,matsize(f)[1], A *= f[i,1]^(f[i,2]%n));
  my(fs=factor(x^n-A)[,1]);
  for(i=1,#fs, if(polsturm(fs[i],[0,+oo]), return(fs[i])));
  error("positive radical missing");
}
check(n,a,b,c) = {
  my(f=radpoly(a/c,n),g=radpoly(b/c,n),fields=polcompositum(f,g,1),R=0);
  for(i=1,#fields, my(T=fields[i], roots=polrootsreal(T[1]));
    for(j=1,#roots,
      if(subst(lift(T[2]),x,roots[j])>0 && subst(lift(T[3]),x,roots[j])>0, R=T[1];break(2))));
  if(!R,error("joint positive embedding missing"));
  my(K=nfinit(R), d=poldegree(R), D=abs(K.disc), fac=factor(D));
  for(i=1,matsize(fac)[1],if((n*a*b*c)%fac[i,1],error("extra ramified prime")));
  foreach(factor(a*b*c)[,1],p,
    if(n%p, my(e=n/gcd(n,valuation(a*b*c,p)), dec=idealprimedec(K,p));
      for(j=1,#dec, if(dec[j].e!=e,error("tame ramification")));
      if(valuation(D,p)!=d*(1-1/e),error("tame discriminant"))));
  print([n,a,c,d,Mat(fac)]);
}
iferr(for(n=4,5,foreach([[1,8,9],[3,125,128],[1,242,243],[2,6436341,6436343]],t,check(n,t[1],t[2],t[3]))), err, print(err);quit(1));
