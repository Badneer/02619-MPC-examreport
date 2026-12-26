function metrics=Run126(augment)
% Run126 compares the saved runs. Run126(true) also runs the augmented NMPC.
% No changes to Run124/125 or their output files. Restart by moving Checkpoint126.mat.
if nargin==0, augment=false; end
assert(islogical(augment) && isscalar(augment),'Use Run126 or Run126(true)');
folder=fileparts(mfilename('fullpath'));
r=load(fullfile(fileparts(folder),'Problem 11','Results11.mat'));
b=load(fullfile(folder,'Results125.mat'),'result'); b=b.result;
t=r.t(:)'; ref=r.ref; assert(isequal(t,0:4:1196) && isequal(b.t,t) && isequal(b.ref,ref));
names={'P4_MPC8','P4_MPC9','P4_MPC10','P5_MPC8','P5_MPC9','P5_MPC10','NMPC'};
runs=[reshape(r.results11(1,2,:),1,3) reshape(r.results11(2,2,:),1,3) {b}];
pick=[4 7]; tag='Comparison126';
if augment
    aug=augmented(folder,r);
    runs{8}=aug; names{8}='NMPC_aug'; pick=[4 7 8]; tag='Comparison126_aug';
    save(fullfile(folder,'Results126_aug.mat'),'aug');
end
rows=zeros(numel(runs),12);
for j=1:numel(runs)
    q=runs{j};
    assert(max(abs(q.Y-q.Z-r.measurement),[],'all')<1e-8,'Measurement noise differs');
    checkPlant(q,r.flow);
    e=q.Z-ref; du=diff([[300;300] q.F],1,2);
    excess=max(0,max(q.Z-[1.5;.05],[-1;-.05]-q.Z));
    rows(j,:)=[4*sum(abs(e),2)' max(abs(du(:))) max(excess,[],2)' sum(abs(du),2)' ...
        4*sum(abs(e(1,t<480))) 4*sum(abs(e(1,t>=480 & t<900))) ...
        4*sum(abs(e(1,t>=900))) mean(e(1,t>=1080)) mean(e(2,t>=1080))];
end
assert(max(abs(rows(:,1)-sum(rows(:,8:10),2)))<1e-7);
metrics=array2table(rows,'RowNames',names,'VariableNames',{'IAE1','IAE2','MaxAbsMove',...
    'MaxLevelExcess1','MaxLevelExcess2','TV1','TV2','IAE1_pre480','IAE1_480to900',...
    'IAE1_from900','MeanError1_last120','MeanError2_last120'});
disp(metrics)
fprintf('NMPC minus P5 MPC8, tank 1 IAE by interval [cm s]: %.3f %.3f %.3f\n',rows(7,8:10)-rows(4,8:10));
if augment
    fprintf('Augmented minus original NMPC, IAE1 and IAE2 [cm s]: %.3f %.3f\n',rows(8,1:2)-rows(7,1:2));
    fprintf('Augmented solve mean %.3f s, max %.3f s\n',mean(aug.seconds),max(aug.seconds));
end
writetable(metrics,fullfile(folder,[tag '.csv']),'WriteRowNames',true);
fig=figure('Name',tag,'Position',[40 40 1120 780]); tiledlayout(3,2);
styles={'b-','r--','k-.'};
for i=1:2
    for row=1:3
        nexttile(2*(row-1)+i); hold on; grid on
        for k=1:numel(pick)
            q=runs{pick(k)};
            if row==1
                plot(t,q.Z(i,:),styles{k},'LineWidth',1.25);
            elseif row==2
                stairs(t,q.F(i,:),styles{k},'LineWidth',1.15);
            else
                plot(t,4*cumsum(abs(q.Z(i,:)-ref(i,:))),styles{k},'LineWidth',1.25);
            end
        end
        if row==1
            stairs(t,ref(i,:),'k:','HandleVisibility','off'); ylabel(sprintf('Tank %d deviation [cm]',i));
        elseif row==2
            ylabel(sprintf('F%d [cm^3/s]',i));
        else
            ylabel(sprintf('Cumulative IAE%d [cm s]',i)); xlabel('Time [s]');
        end
        xline(480,'k:','HandleVisibility','off'); xline(900,'k:','HandleVisibility','off'); xlim([0 1200]);
        if i==1 && row==1, legend(names(pick),'Interpreter','none','Location','best'); end
    end
end
sgtitle('Nonlinear plant | F3 step at 480 s | Target reset at 900 s');
exportgraphics(fig,fullfile(folder,[tag '.png']),'Resolution',180);
end

function checkPlant(q,flow)
% Replay commands to verify that the same nonlinear plant and disturbances were used.
xs=380.1327*([290;350;110;140]/1.2272).^2/1962; m=xs;
for k=1:300
    assert(norm((m(1:2)-xs(1:2))/380.1327-q.Z(:,k),inf)<1e-6,'Plant or disturbance mismatch');
    u=q.F(:,k);
    for j=1:16
        v=1.2272*sqrt(1962*m/380.1327);
        m=m+.25*([.6*u(1)+v(3);.7*u(2)+v(4);.3*u(2);.4*u(1)]+[0;0;20+flow(:,16*(k-1)+j)]-v);
    end
end
end

function result=augmented(folder,r)
n=300;
file=fullfile(folder,'Checkpoint126.mat');
d=load(fullfile(folder,'Results123.mat'),'p','cfg','thetaHat','exitflag');
assert(d.exitflag>0,'Check identification exit flag');

r.t=reshape(r.t,1,[]);
assert(isequal(r.t,0:4:1196) && isequal(size(r.flow),[2 4801]) && ...
    isequal(size(r.measurement),[2 300]) && isequal(size(r.ref),[2 300]));
c=d.cfg; C=c.C; R=c.R; Ts=4; dt=.25; us=[300;300]; base=C*c.x;
assert(c.dt*c.M==Ts && norm(model(c.x,us,d.p),inf)<1e-8);
p=d.p; p.gamma=d.thetaHat(:); % EKF and controller use the identified model
% OU flows plus two random walk biases. SD 0.25 per 4 s as in P5 MPC.
C=[C zeros(2)]; p.Q=blkdiag(p.Q,(.25^2/Ts)*eye(2));
controller=which('Run124');
assert(~isempty(controller),'Put Run124.m beside Run126.m');
signature={d,r.flow,r.measurement,r.ref,fileread(controller),fileread(fullfile(folder,'Run126.m'))};
if isfile(file)
    old=load(file,'s','signature');
    assert(isequaln(signature,old.signature),'Inputs or code changed. Move Checkpoint126.mat before restarting.');
    s=old.s;
else
    s.done=0; s.m=c.x(1:4); s.x=[c.x;0;0]; s.P=blkdiag(c.P,zeros(2)); s.warm=[]; s.prev=us;
    s.Z=zeros(2,300); s.Y=s.Z; s.F=s.Z; s.Xhat=zeros(8,300);
    s.sec=zeros(1,300); s.iter=s.sec; s.flag=s.sec; s.retry=s.sec; s.violation=s.sec;
end
fprintf('Completed %d of 300. Requested first %d samples.\n',s.done,n);
for k=s.done+1:n
    % Only two noisy levels reach the estimator. No true disturbances or future targets.
    s.Z(:,k)=C(:,1:4)*s.m-base;
    s.Y(:,k)=s.Z(:,k)+r.measurement(:,k);
    K=(s.P*C')/(C*s.P*C'+R);
    x=s.x+K*(base+s.Y(:,k)-C*s.x);
    T=eye(8)-K*C; P=T*s.P*T'+K*R*K';
    s.Xhat(:,k)=x;
    % Over the prediction horizon the bias is held at its current estimate.
    % Total flow reverts to mu+bias, exactly equivalent to OU + constant bias.
    xp=x(1:6); xp(5:6)=xp(5:6)+x(7:8);
    ctrl=d; ctrl.p.mu=d.p.mu+x(7:8);
    timer=tic;
    try
        o=Run124(xp,s.prev,base+r.ref(:,k),s.warm,ctrl);
    catch err
        if isempty(s.warm) || ~contains(err.message,'NMPC solve failed'), rethrow(err); end
        fprintf('Step %d: retry with constant initial plan\n',k);
        s.retry(k)=1;
        o=Run124(xp,s.prev,base+r.ref(:,k),[],ctrl);
    end
    s.sec(k)=toc(timer); s.iter(k)=o.iterations; s.flag(k)=o.exitflag;
    s.violation(k)=o.violation;
    u=o.u; s.F(:,k)=u; s.prev=u; s.warm=o.warm;
    % Nonlinear plant, true fractions, Euler grid and disturbance deviations from Run11.
    for j=1:16
        h=16*(k-1)+j;
        f=model([s.m;d.p.mu+r.flow(:,h)],u,d.p);
        s.m=s.m+dt*f(1:4);
    end
    % Continuous-discrete EKF prior for next sample. Same RK4 as 12.2.
    for j=1:16
        [a,B]=rhs(x,P,u,p);
        [b,D]=rhs(x+dt*a/2,P+dt*B/2,u,p);
        [e,F]=rhs(x+dt*b/2,P+dt*D/2,u,p);
        [g,H]=rhs(x+dt*e,P+dt*F,u,p);
        x=x+dt*(a+2*b+2*e+g)/6;
        P=P+dt*(B+2*D+2*F+H)/6; P=(P+P')/2;
    end
    assert(all(isfinite(x)) && all(x(1:4)>0) && all(s.m>0) && min(eig(P))>=-1e-8);
    s.x=x; s.P=P; s.done=k;
    tmp=[tempname(folder) '.mat']; save(tmp,'s','signature'); movefile(tmp,file,'f');
    if k==1 || mod(k,5)==0 || k==n
        fprintf('%d/%d | %d iterations | %.3f s | approx %.1f min remaining\n',...
            k,n,o.iterations,s.sec(k),mean(s.sec(1:k))*(n-k)/60);
        drawnow
    end
end
idx=1:n; t=r.t(idx); ref=r.ref(:,idx); Z=s.Z(:,idx); U=s.F(:,idx);
moves=diff([us U],1,2);
result=struct('t',t,'ref',ref,'Z',Z,'Y',s.Y(:,idx),'F',U,'moves',moves,...
    'Xhat',s.Xhat(:,idx),'seconds',s.sec(idx),'iterations',s.iter(idx),...
    'exitflag',s.flag(idx),'retry',s.retry(idx),'gamma',p.gamma,'violation',s.violation(idx));
end

function [f,dP]=rhs(x,P,u,p)
[f0,A0]=model(x(1:6),u,p);
f=[f0;0;0]; f(3:4)=f(3:4)+p.rho*x(7:8);
A=blkdiag(A0,zeros(2)); A(3:4,7:8)=p.rho*eye(2);
dP=A*P+P*A'+p.Q;
end

function [f,A]=model(x,u,p)
m=x(1:4); d=x(5:6); assert(all(m>0),'Tank mass must be positive');
q=p.a*sqrt(2*p.g*m/(p.rho*p.area));
in=[p.gamma.*u+q(3:4);flipud((1-p.gamma).*u)+d];
f=[p.rho*(in-q);p.rate*(p.mu-d)];
if nargout>1
    r=p.rho*q./(2*m);
    A=diag([-r;-p.rate;-p.rate]);
    A(1,3)=r(3); A(2,4)=r(4);
    A(3,5)=p.rho; A(4,6)=p.rho;
end
end
