function s=plate(n,nz,t,thin,source)
validateattributes([n nz],{'numeric'},{'positive','integer','finite'})
assert(t>0 && source>0 && source<=.1)
dx=.1/n; dz=t/nz; k=167; h=5000;
x=((1:n)'-.5)*dx-.05;
% 热源覆盖面积按交叠积分，避免粗网格改变总热耗
w=max(0,min(x+dx/2,source/2)-max(x-dx/2,-source/2));
Q=1000*(w*w')/source^2;
N=n*n; I=speye(n);
L=k*dz*(kron(I,lineK(n))+kron(lineK(n),I));
K=kron(speye(nz),L)+kron(lineK(nz),speye(N))*k*dx^2/dz;
gb=dx^2/(1/h+(~thin)*dz/(2*k));
j=N*(nz-1)+(1:N);
K(j,j)=K(j,j)+gb*speye(N);
b=zeros(N*nz,1); b(1:N)=Q(:);
s.T=reshape(K\b,n,n,nz)+40;
s.x=x; s.top=s.T(:,:,1)+(~thin)*Q*dz/(2*k*dx^2);
s.flux=gb*(s.T(:,:,end)-40)/dx^2;
s.peak=max(s.top,[],'all');
s.balance=sum(s.flux,'all')*dx^2-1000;
end
