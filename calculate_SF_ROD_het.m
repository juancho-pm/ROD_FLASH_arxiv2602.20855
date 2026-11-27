function [SF_conv, SF_flash] = calculate_SF_ROD_het(oxi_id, alpha_vec, alpha_beta, dose, dose_rate, dt, km, OERa, OERb, option)
    
%INFO: function computing the effect of ROD on the surviving fraction SF for
%heterogeneous oxygen distribution, by using different methods

%INPUTS
%oxy_id: ID of the (previously computed) heterogeneous oxygen distribution
    %(Gonzalez-Crespo et al PMB 2024): two heterogeneous distribution were 
    %investigated: id=33, moderately well oxygenated cells; id=90, poorly
    %oxygenated cells

%alpha_vec: LQ linear parameter
%beta_vec: LQ quadratic parameter
%dose: dose
%dose_rate: dose rate
%dt: time discretization (typically 1e-3 s) (NOTE: dt must match the time
    %step used to calculate the evolution of the oxygenation)
%km: OER k-parameter (oxygen partial pressure at which the OERs equal the
    %half-maximum value)
%OER_a0: maximum OER alpha
%OER_b0: maximum OER beta
%option: flag accounting for the type o calculation
    %option=1: the output SF_flash contains the values of SF only for dose D for each of the 4 models 
    %option=0: the output SF_flash contains the values of SF for all times steps until reaching dose D, only for model 5 (LQ diff) 


%OUTPUTS
%SF_conv: surviving fraction for CONV-RT
%SF_flash: surviving fraction for FLASH-RT (different methods, dependent on the input "option")


    t = dose/dose_rate;
    ind_t= round(t/dt) + 1;

   
    %we load the heterogeneous oxygen distribution
    load(['oxy_' num2str(oxi_id) '_G_025.mat'], 'u_flash', 'u', 'model');
    u0=u;
    u = u_flash(:,1:ind_t);
    
    alpha = alpha_vec;
    beta = alpha/alpha_beta;
    
    if option==1

        %method 1 (article): Taylor, averaging SF
        [SF_conv, SF_flash(1)] = getSF1(u0, u, model, dt, t, alpha, beta, dose, km, OERa, OERb);
    
        %method 2 (article): Song, averaging alpha and beta
        [SF_flash(2)] = getSF2(u, model, dt, t, alpha, beta, dose, km, OERa, OERb);
    
        %method 3 (article): Petersson, averaging OERs
        [SF_flash(3)] = getSF3(u, model, dt, t, alpha, beta, dose, km, OERa, OERb);
        
        %method 5 (article): LQ dif        
        aux=getSF5(u, model, dt, t, alpha, beta, dose_rate, km, OERa, OERb);
        [SF_flash(4)] = aux(end);

    else
        [SF_flash] = getSF5(u, model, dt, t, alpha, beta, dose_rate, km, OERa, OERb);    
    end


end


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function [SFc, SFf] = getSF1(u0, u_flash, model, dt, T, alpha, beta, D, Km, OER_a, OER_b)

        %method Taylor

        [~, tri_areas, var_tri, ~, total_area]  = ponderation(u0, model);
        SFc = sum(calculateSF(var_tri, alpha, beta, D, Km, OER_a, OER_b).*tri_areas)/total_area;   
        
        n_tri = length(var_tri);
        n_tempo = size(u_flash,2);
        SF(1:n_tri,1:n_tempo)=0;

        for i=1:n_tempo
            [~, ~, var_tri, ~, ~]  = ponderation(u_flash(:,i), model);
            [OER_alpha, OER_betha]= getOERs(var_tri, Km, OER_a, OER_b);
            SF(:,i) = exp((-(alpha./OER_alpha).*D - (beta./((OER_betha).^2)).*(D.^2)));
        end
        
        %Surviving fraction FLASH-RT

        [areaMesh, tri_areas] = area(model.Mesh);
        if size(SF,2)>1
            SF_t=sum(SF'*dt/(T+dt));
        else
            SF_t=SF'*dt/(T+dt);
        end
        SFf=sum(SF_t.*tri_areas./areaMesh);

end


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function SF = getSF2(u_flash, model, dt, T, alpha_ox, beta_ox, D, Km, OER_a, OER_b)

%method Song

        n_tempo = size(u_flash,2);
        
        for i=1:n_tempo
            [~, ~, var_tri, ~, ~]  = ponderation(u_flash(:,i), model);
            [OER_alpha, OER_beta]= getOERs(var_tri, Km, OER_a, OER_b);
            alpha(:,i) = alpha_ox./OER_alpha;
            beta(:,i) = beta_ox./((OER_beta).^2);
        end
        
        %Surviving fraction FLASH-RT

        
        %time integral
        n_tri=size(alpha, 1); 
        for i=1:n_tri
            alpha2(i)=sum(alpha(i,:))*dt/(T+dt);
            beta2(i)=sum(beta(i,:))*dt/(T+dt);
        end
        SF=exp(-alpha2*D-beta2*D^2);
        
        %space integral
        [areaMesh, tri_areas] = area(model.Mesh);        
        SF= sum(SF.*tri_areas./areaMesh);

end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function SF = getSF3(u_flash, model, dt, T, alpha_ox, beta_ox, D, Km, OER_a, OER_b)

%method Petersson

        n_tempo = size(u_flash,2);
        [~, ~, var_tri, ~, ~]  = ponderation(u_flash(:,1), model);
        n_tri=length(var_tri);

        OER_alpha(n_tri,n_tempo)=0;
        OER_beta(n_tri,n_tempo)=0;

        for i=1:n_tempo
            [~, ~, var_tri, ~, ~]  = ponderation(u_flash(:,i), model);
            [aa, bb]= getOERs(var_tri, Km, OER_a, OER_b);
            OER_alpha(:,i)=1./aa;
            OER_beta(:,i)=1./bb;
        end

        
        %Surviving fraction FLASH-RT

        for i=1:n_tri
            OER_a2(i)=sum(OER_alpha(i,:))*dt/(T+dt);
            OER_b2(i)=sum(OER_beta(i,:))*dt/(T+dt);
        end

        %parche para definir o or como multiplicativo: Feb 26
        SF=exp(-alpha_ox.*OER_a2*D - beta_ox.*(OER_b2.^2)*D^2);

        [areaMesh, tri_areas] = area(model.Mesh);        
        SF= sum(SF.*tri_areas./areaMesh);

end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function [SF] = getSF5(u_flash, model, dt, T, alpha_ox, beta_ox, dose_rate, km, OER_a0, OER_b0)

%method LQ diff

        tsf=(0:dt:T);
        pp = spline(tsf,u_flash);
    
        
        %Runge kutta
        
        n_tempo = length(tsf)-1;
        [~, ~, var_tri, ~, ~]  = ponderation(u_flash(:,1), model);
        n_tri=length(var_tri);
        
        f = @(tsf,y,alpha,beta) y*(-alpha*dose_rate-2*beta*dose_rate^2*tsf);

        y(1:n_tri)=1;  

        [areaMesh, tri_areas] = area(model.Mesh);
        SF(1:n_tempo)=1;
        for i=1:n_tempo
            if i==1
                u=ppval(pp, tsf(i));
                [~, ~, var_tri, ~, ~]  = ponderation(u, model);
                [OER_a, OER_b] = getOERs(var_tri, km, OER_a0, OER_b0);
                alpha = alpha_ox./OER_a;
                beta = beta_ox./(OER_b.^2);
    
                u2=ppval(pp, tsf(i+1));
                [~, ~, var_tri, ~, ~]  = ponderation(u2, model);
                [OER_a, OER_b] = getOERs(var_tri, km, OER_a0, OER_b0);
                alpha2 = alpha_ox./OER_a;
                beta2 = beta_ox./(OER_b.^2);
            else
                u2=ppval(pp, tsf(i+1));
                [~, ~, var_tri, ~, ~]  = ponderation(u2, model);
                [OER_a, OER_b] = getOERs(var_tri, km, OER_a0, OER_b0);
                alpha2 = alpha_ox./OER_a;
                beta2 = beta_ox./(OER_b.^2);
            end


            for j=1:n_tri           

                k_1 = f(tsf(i), y(j),alpha(j), beta(j));
                k_2 = f(tsf(i)+0.5*dt, y(j)+0.5*dt*k_1, (alpha(j)+alpha2(j))/2, (beta(j)+beta2(j))/2);
                k_3 = f((tsf(i)+0.5*dt), (y(j)+0.5*dt*k_2), (alpha(j)+alpha2(j))/2, (beta(j)+beta2(j))/2);
                k_4 = f((tsf(i)+dt), (y(j)+k_3*dt), alpha2(j), beta2(j));
                y(j) = y(j) + (1/6)*(k_1+2*k_2+2*k_3+k_4)*dt;

            end

            SF(i) = sum(y.*tri_areas./areaMesh);

            alpha = alpha2;
            beta = beta2;
        end


end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function [OER_a, OER_b] = getOERs(u, K, OER_ma, OER_mb)
%Oxygen Enhacement Ratio Sovik et al. (2006)

    OER_a = OER_ma.*(u+K)./((u.*OER_ma)+K);
    OER_b = OER_mb.*(u+K)./((u.*OER_mb)+K);

end
