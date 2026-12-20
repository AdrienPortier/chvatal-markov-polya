\\ Recalcule G_L (left.gp) puis compare au certificat du fil de preuve
\r left.gp
\r their_gauche.gp
Den=subst((1+y)^dPQ*prod(t=0,Im-1,Dk+3*nu*(1+y)*(1+(1+t)*y))*Dk^(dA-Im)*Dkp^dB,nu,u/201);
D=Gt-G; print("Gt==G ? ",D==0);
q=D/(201^2*u*Den); print("quotient constant ? ",type(q)=="t_INT"||type(q)=="t_FRAC"||(type(q)=="t_POL"&&poldegree(q,u)<=0&&poldegree(q,y)<=0&&poldegree(q,tt)<=0));
print("=> Gt = G + (tauL - tau_fil)*201^2*u*Den, avec tau_fil = ", tauL - q, " ~ ", (tauL-q)*1., " ; mon tauL exact ~ ",tauL*1.);
