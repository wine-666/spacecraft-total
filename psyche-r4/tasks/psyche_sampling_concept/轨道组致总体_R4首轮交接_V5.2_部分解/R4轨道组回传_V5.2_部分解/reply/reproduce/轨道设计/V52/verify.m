function verify
opts=odeset('RelTol',1e-11,'AbsTol',1e-10,'MaxStep',5);
A=readmatrix('low1600_1.csv'); w=2*pi/(4.196*3600);
for m=[1558.728096551]
 x=[411000;0;A(1,4);m;0];t=0;profile=[];
 for j=1:size(A,1)
   f=A(j,6:7)'*m/1600;
   [ts,y]=ode113(@(tt,z) dyn(z,f),linspace(0,A(j,1),ceil(A(j,1)/0.1)+1),x,opts);
   profile=[profile; t+ts,y,repmat(f',numel(ts),1)];
   x=y(end,:)';t=t+ts(end);
 end
 disp([m x' x(3)-w*x(1)])
 h=x(1)-111000;u=x(2);duration=(h-.5)/(-u);
 for j=1:2
   tf=[duration -1/u];acc=[0 u^2];
   [ts,y]=ode113(@(tt,z) dyn(z,terminal(z,w,acc(j))),linspace(0,tf(j),ceil(tf(j)*10)+1),x,opts);
   f=zeros(numel(ts),2);
   for k=1:numel(ts),f(k,:)=terminal(y(k,:)',w,acc(j))';end
   profile=[profile;t+ts,y,f];x=y(end,:)';t=t+ts(end);
 end
 disp([m x(1)-111000 x(2) x(3)-w*x(1) m-x(4) t max(hypot(profile(:,7),profile(:,8)))])
 ix=find(profile(:,5)<=m-20,1);disp(profile(ix,:));
 writematrix(profile,sprintf('replay%d.csv',floor(m)));
end
end
function a=terminal(z,w,g)
a=z(4)*[1.601e9/z(1)^2-z(3)^2/z(1)+g;2*z(2)*z(3)/z(1)];
end
function a=dyn(z,f)
a=[z(2);z(3)^2/z(1)-1.601e9/z(1)^2+f(1)/z(4);-z(2)*z(3)/z(1)+f(2)/z(4);-norm(f)/(220*9.80665*cosd(15));z(3)/z(1)];
end

