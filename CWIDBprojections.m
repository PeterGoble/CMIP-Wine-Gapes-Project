%This script is what we'll use to look at daily CMIP6 tmin data for 
%2015-2100 from various climate models.

%read lat, lon, and time 

lat = ncread('westernRegion/CNRM-CM6-1/tasmin.CNRM-CM6-1.historical.r1i1p1f2.1950-2014.LOCA_16thdeg_v20220413.s_west.nc','lat');
lon = ncread('westernRegion/CNRM-CM6-1/tasmin.CNRM-CM6-1.historical.r1i1p1f2.1950-2014.LOCA_16thdeg_v20220413.s_west.nc','lon');

lat = lat(99:164);
lon = lon(96:209);
lon = lon - 360;

time = linspace(0,0,55152);
time(1:23741) = ncread('westernRegion/CNRM-CM6-1/tasmin.CNRM-CM6-1.historical.r1i1p1f2.1950-2014.LOCA_16thdeg_v20220413.s_west.nc','time');
time = permute(time,[2 1]);

%import shapefiles

states = shaperead('usastatelo', 'UseGeoCoords', true); %shapefiles
counties = shaperead('tl_2012_us_county.shp','UseGeoCoords',true);

%% Reading PRISM Data (last 30 years of CMIP6 historical timeseries)

yrs = ['1984';'1985';'1986';'1987';'1988';'1988';'1989';'1990';'1991';'1992';...
    '1993';'1994';'1995';'1996';'1997';'1998';'1999';...
    '2000';'2001';'2002';'2003';'2004';'2005';'2006';'2007';'2008';'2009';...
    '2010';'2011';'2012';'2013';'2014'];

mos = ['01';'02';'03';'04';'05';'06';'07';'08';'09';'10';'11';'12'];
dys = ['01';'02';'03';'04';'05';'06';'07';'08';'09';'10';'11';'12';...
    '13';'14';'15';'16';'17';'18';'19';'20';'21';'22';'23';'24';'25';'26';...
    '27';'28';'29';'30';'31'];

K = [31 30 31 31 28 31 30 31 30 31 31 30];

lats = linspace(24.0625,49.9375,621);
lons = linspace(-125.0208,-66.4792,1405);
lats = lats(310:407);
lons = lons(385:554);


pravwymins = zeros(98,170,365); %PRISM average water year mins


z = 1;

for i = 1:30
    jd = 1;
    for j = 1:12
        for k = 1:K(j)
            if j < 4
                filename = sprintf('H:/PRISM Data/Minimum Temperature/%s/PRISM_tmin_stable_4kmD2_%s%s%s_bil.bil',yrs(i,:),yrs(i,:),mos(j+9,:),dys(k,:));
            else
                filename = sprintf('H:/PRISM Data/Minimum Temperature/%s/PRISM_tmin_stable_4kmD2_%s%s%s_bil.bil',yrs(i+1,:),yrs(i+1,:),mos(j-3,:),dys(k,:));
            end
            a = multibandread(filename,[621 1405 1],'float32',0,'bil','ieee-le');
            % a = permute(a,[2,1]);
            for c = 1:1405
                a(:,c) = flip(a(:,c));
            end
            a = a(310:407,385:554);
            a = a.*9./5+32;

            pravwymins(:,:,jd) = pravwymins(:,:,jd) + a./30;

            jd = jd + 1;
        end
    end
    disp(i)
end

figure; ax = usamap([36.6 41.4],[-109.4 -101.6]);
pcolorm(lats,lons,squeeze(pravwymins(:,:,1)))
colorbar
geoshow(counties,'facecolor','none')
colormap(flipud(viridis_cmap))
geoshow(counties,'facecolor','none')
title({'PRISM Estimated Oct 1 Mean Mins 1985-2014'})
caxis([20 50])

%% Bias Correcting CMIP Data on a monthly basis using 1991-2020 PRISM dat

cmavwymins = zeros(66,114,365); %CMIP average water year mins

model_list = {'ACCESS-CM2','ACCESS-ESM1-5','AWI-CM-1-1-MR','BCC-CSM2-MR',...
    'CanESM5','CNRM-CM6-1','CNRM-ESM2-1',...
    'EC-Earth3','EC-Earth3-Veg','GFDL-ESM4',...
    'INM-CM4-8','IPSL-CM6A-LR','KACE-1-0-G',...
    'MPI-ESM1-2-HR','MPI-ESM1-2-LR','MRI-ESM2-0','NorESM2-LM',...
    'NorESM2-MM'};

lyrs = [1246 1246+1461 1246+2*1461 1246+3*1461 1246+4*1461 1246+5*1461 1246+6*1461];


for k = 1:18
    blarg = zeros(66,114,10950);
    if k == 6 || k == 7
        ext = 'f2';
    else
        ext = 'f1';
    end

    filename = sprintf('westernRegion/%s/tasmin.%s.historical.r1i1p1%s.1950-2014.LOCA_16thdeg_v20220413.s_west.nc',char(model_list(k)),char(model_list(k)),ext);
    tminHist = ncread(filename,'tasmin');
    tminHist = permute(tminHist,[2 1 3]);
    tminHist = tminHist(99:164,96:209,:);
    
    tminHist = tminHist - 273.15;
    tminHist = tminHist*9/5 + 32;

    tminHist = tminHist(:,:,12692:23648);
    
    for m = 1:length(lyrs)
        if m == 1
            blarg(:,:,1:lyrs(m)) = tminHist(:,:,1:lyrs(m));
        elseif m == 7
            blarg(:,:,lyrs(m-1)+1:365*30) = tminHist(:,:,lyrs(m-1)+m+1:length(tminHist));
        else
            blarg(:,:,lyrs(m-1)+1:lyrs(m)) = tminHist(:,:,lyrs(m-1)+m+1:lyrs(m)+m);
        end
    end

    tminHist = blarg;
    disp(length(tminHist)/365);

    for x = 1:365
        for i = 1:66
            for j = 1:114
                cmavwymins(i,j,x) = cmavwymins(i,j,x) + mean(tminHist(i,j,x:365:10950))./18;
            end
        end
    end

    disp(k)
end



pregrid = zeros(66,114,365);
use = zeros(66,114,2);

for i = 1:66
    cost = 100;
    for x = 1:98
        if abs(lat(i) - lats(x)) < cost
            cost = abs(lat(i) - lats(x));
            use(i,:,1) = x;
        end
    end
end

for j = 1:114
    cost = 100;
    for y = 1:170
        if abs(lon(j) - lons(y)) < cost
            cost = abs(lon(j) - lons(y));
            use(:,j,2) = y;
        end
    end
end

for i = 1:66
    for j = 1:114
        pregrid(i,j,:) = pravwymins(use(i,j,1),use(i,j,2),:);
    end
end

% for i = 1:66
%     for j = 1:114
%         cost = 100000;
%         for x = 1:98
%             for y = 1:170
%                 s1 = [lat(i),lon(j)];
%                 s2 = [lats(x),lons(y)];
%                 if distance(s1,s2) < cost
%                     cost = distance(s1,s2);
%                     use(i,j,1) = x;
%                     use(i,j,2) = y;
%                 end
%             end
%         end
%         pregrid(i,j,:) = pravwymins(use(i,j,1),use(i,j,2),:);
%         disp(j)
%     end
%     disp(i)
% end

figure; ax = usamap([36.6 41.4],[-109.4 -101.6]);
pcolorm(lat,lon,squeeze(cmavwymins(:,:,1)))
colorbar
geoshow(counties,'facecolor','none')
colormap(flipud(viridis_cmap))
geoshow(counties,'facecolor','none')
title({'CMIP Estimated Oct 1 Mean Mins 1985-2014'})
caxis([20 50])

figure; ax = usamap([36.6 41.4],[-109.4 -101.6]);
pcolorm(lat,lon,squeeze(pregrid(:,:,1)))
colorbar
geoshow(counties,'facecolor','none')
colormap(flipud(viridis_cmap))
geoshow(counties,'facecolor','none')
title({'PRISM Regridded Estimated Oct 1 Mean Mins 1985-2014'})
caxis([20 50])

figure; ax = usamap([36.6 41.4],[-109.4 -101.6]);
pcolorm(lats,lons,squeeze(pravwymins(:,:,1)))
colorbar
geoshow(counties,'facecolor','none')
colormap(flipud(viridis_cmap))
geoshow(counties,'facecolor','none')
title({'PRISM Estimated Oct 1 Mean Mins 1985-2014'})
caxis([20 50])

figure; ax = usamap([36.6 41.4],[-109.4 -101.6]);
pcolorm(lat,lon,squeeze(pregrid(:,:,1))-squeeze(cmavwymins(:,:,1)))
colorbar
geoshow(counties,'facecolor','none')
colormap(flipud(viridis_cmap))
geoshow(counties,'facecolor','none')
title({'PRISM - CMIP Estimated Oct 1 Mean Mins 1985-2014'})

yarg = linspace(0,0,365);
blarg = linspace(0,0,365);

for i = 1:365
    yarg(i) = mean(mean(pregrid(:,:,i)));
    blarg(i) = mean(mean(cmavwymins(:,:,i)));
end

figure; plot(yarg)
hold on
grid on
plot(blarg)

%bais corrections
bcs = zeros(66,114,12); %lax x lon x month
mbreaks = [1 32 62 93 124 152 183 213 244 274 305 336 366];
for i = 1:66
    for j = 1:114
        for k = 1:12
            bcs(i,j,k) = mean(pregrid(i,j,mbreaks(k):mbreaks(k+1)-1))...
                - mean(cmavwymins(i,j,mbreaks(k):mbreaks(k+1)-1));
        end
    end
end

figure; ax = usamap([36.6 41.4],[-109.4 -101.6]);
pcolorm(lat,lon,squeeze(bcs(:,:,4)))
colorbar
geoshow(counties,'facecolor','none')
colormap(flipud(corrcmap))
geoshow(counties,'facecolor','none')
title({'PRISM - CMIP Estimated Oct 1 Mean Mins 1985-2014'})
caxis([-5 5])

%%

%read full timeseries for each ssp (this will be eventually be looped
%through for each model once we figure out how to complete this process for
%a single model)

nt245 = zeros(66,114,55152);
nt370 = zeros(66,114,55152);
nt585 = zeros(66,114,55152);

%sanity check plot
% figure; ax = usamap([36.6 41.4],[-109.4 -101.6]);
% pcolorm(lat,lon,squeeze(nt245(:,:,20000)))
% colorbar
% geoshow(counties,'facecolor','none')

%What is the average probability of a killing freeze now, at mid-century,
%and at end-of-century 

kavN = zeros(66,114,18); %probability 1971-2000 [lat x lon x model]
kavM = zeros(66,114,3,18); %probability 2035-2064 [lat x lon x ssp x model]
kavL = zeros(66,114,3,18); %probability 2071-2100 [lat x lon x ssp x model]

%hybrids

hkavN = zeros(66,114,18); %probability 1971-200 [lat x lon x model]
hkavM = zeros(66,114,3,18); %probability 2035-2064 [lat x lon x ssp x model]
hkavL = zeros(66,114,3,18); %probability 2071-2100 [lat x lon x ssp x model]

%cold hardy hybrids

ckavN = zeros(66,114,18); %probability 1971-200 [lat x lon x model]
ckavM = zeros(66,114,3,18); %probability 2035-2064 [lat x lon x ssp x model]
ckavL = zeros(66,114,3,18); %probability 2071-2100 [lat x lon x ssp x model]

tkav = zeros(66,114,151,3,3); %model average probability [lat x lon x year x ssp x hybrid?c/y/n]

%adding to this loop to compute plant hardiness zones now and in the future
%to do this, we will find the minimum temperature for each winter, and then
%compare the mid and late 21st century average plant hardiness to
%1971-2000 plant hardiness similar to the CCiC report

% ytmin = zeros(66,114,151,3); %winter min temperature [lat x lon x year x ssp]
% ytmin(:,:,:,:) = 100; %set mins to 100 to start
% ph = zeros(66,114,3,3); %average plant hardiness figure [lat x lon x ssp x time period]

model_list = {'ACCESS-CM2','ACCESS-ESM1-5','AWI-CM-1-1-MR','BCC-CSM2-MR',...
    'CanESM5','CNRM-CM6-1','CNRM-ESM2-1',...
    'EC-Earth3','EC-Earth3-Veg','GFDL-ESM4',...
    'INM-CM4-8','IPSL-CM6A-LR','KACE-1-0-G',...
    'MPI-ESM1-2-HR','MPI-ESM1-2-LR','MRI-ESM2-0','NorESM2-LM',...
    'NorESM2-MM'};


for k = 1:18 %model
    if k == 6 || k == 7
        ext = 'f2';
    else
        ext = 'f1';
    end

    filename = sprintf('westernRegion/minimum_temperature/%s/tasmin.%s.historical.r1i1p1%s.1950-2014.LOCA_16thdeg_v20220413.s_west.nc',char(model_list(k)),char(model_list(k)),ext);
    tminHist = ncread(filename,'tasmin');
    tminHist = permute(tminHist,[2 1 3]);
    tminHist = tminHist(99:164,96:209,:);
    
    tminHist = tminHist - 273.15;
    % tminHist = tminHist*9/5 + 32;
    
    nt245(:,:,1:23741) = tminHist;
    nt370(:,:,1:23741) = tminHist;
    nt585(:,:,1:23741) = tminHist;
    clear tminHist

    for i = 1:3 %ssp
        if i == 1
            
            filename = sprintf('westernRegion/minimum_temperature/%s/tasmin.%s.ssp245.r1i1p1%s.2015-2044.LOCA_16thdeg_v20220413.s_west.nc',char(model_list(k)),char(model_list(k)),ext);
            F1 = ncread(filename,'tasmin');
            F1 = permute(F1,[2 1 3]);
            F1 = F1(99:164,96:209,:);
            F1 = F1 - 273.15;
            % F1 = F1*9/5+32; not converting to Fahrenheit in manuscript
            nt245(:,:,23742:34699) = F1;
            clear F1
            
            filename = sprintf('westernRegion/minimum_temperature/%s/tasmin.%s.ssp245.r1i1p1%s.2045-2074.LOCA_16thdeg_v20220413.s_west.nc',char(model_list(k)),char(model_list(k)),ext);
            F2 = ncread(filename,'tasmin');
            F2 = permute(F2,[2 1 3]);
            F2 = F2(99:164,96:209,:);
            F2 = F2 - 273.15;
            % F2 = F2*9/5+32;
            nt245(:,:,34700:45656) = F2;
            clear F2
            
            filename = sprintf('westernRegion/minimum_temperature/%s/tasmin.%s.ssp245.r1i1p1%s.2075-2100.LOCA_16thdeg_v20220413.s_west.nc',char(model_list(k)),char(model_list(k)),ext);
            F3 = ncread(filename,'tasmin');
            F3 = permute(F3,[2 1 3]);
            F3 = F3(99:164,96:209,:);
            F3 = F3 - 273.15;
            % F3 = F3*9/5+32;
            nt245(:,:,45657:55152) = F3;
            clear F3
            
        elseif i == 2
            filename = sprintf('westernRegion/minimum_temperature/%s/tasmin.%s.ssp370.r1i1p1%s.2015-2044.LOCA_16thdeg_v20220413.s_west.nc',char(model_list(k)),char(model_list(k)),ext);
            F1 = ncread(filename,'tasmin');
            F1 = permute(F1,[2 1 3]);
            F1 = F1(99:164,96:209,:);
            F1 = F1 - 273.15;
            % F1 = F1*9/5+32;
            nt370(:,:,23742:34699) = F1;
            clear F1
            
            filename = sprintf('westernRegion/minimum_temperature/%s/tasmin.%s.ssp370.r1i1p1%s.2045-2074.LOCA_16thdeg_v20220413.s_west.nc',char(model_list(k)),char(model_list(k)),ext);
            F2 = ncread(filename,'tasmin');
            F2 = permute(F2,[2 1 3]);
            F2 = F2(99:164,96:209,:);
            F2 = F2 - 273.15;
            % F2 = F2*9/5+32;
            nt370(:,:,34700:45656) = F2;
            clear F2
            
            filename = sprintf('westernRegion/minimum_temperature/%s/tasmin.%s.ssp370.r1i1p1%s.2075-2100.LOCA_16thdeg_v20220413.s_west.nc',char(model_list(k)),char(model_list(k)),ext);
            F3 = ncread(filename,'tasmin');
            F3 = permute(F3,[2 1 3]);
            F3 = F3(99:164,96:209,:);
            F3 = F3 - 273.15;
            % F3 = F3*9/5+32;
            nt370(:,:,45657:55152) = F3;
            clear F3
            
        elseif i == 3
            filename = sprintf('westernRegion/minimum_temperature/%s/tasmin.%s.ssp585.r1i1p1%s.2015-2044.LOCA_16thdeg_v20220413.s_west.nc',char(model_list(k)),char(model_list(k)),ext);
            F1 = ncread(filename,'tasmin');
            F1 = permute(F1,[2 1 3]);
            F1 = F1(99:164,96:209,:);
            F1 = F1 - 273.15;
            % F1 = F1*9/5+32;
            nt585(:,:,23742:34699) = F1;
            clear F1
            
            filename = sprintf('westernRegion/minimum_temperature/%s/tasmin.%s.ssp585.r1i1p1%s.2045-2074.LOCA_16thdeg_v20220413.s_west.nc',char(model_list(k)),char(model_list(k)),ext);
            F2 = ncread(filename,'tasmin');
            F2 = permute(F2,[2 1 3]);
            F2 = F2(99:164,96:209,:);
            F2 = F2 - 273.15;
            % F2 = F2*9/5+32;
            nt585(:,:,34700:45656) = F2;
            clear F2
            
            filename = sprintf('westernRegion/minimum_temperature/%s/tasmin.%s.ssp585.r1i1p1%s.2075-2100.LOCA_16thdeg_v20220413.s_west.nc',char(model_list(k)),char(model_list(k)),ext);
            F3 = ncread(filename,'tasmin');
            F3 = permute(F3,[2 1 3]);
            F3 = F3(99:164,96:209,:);
            F3 = F3 - 273.15;
            % F3 = F3*9/5+32;
            nt585(:,:,45657:55152) = F3;
            clear F3
            
        end
        disp(i)
    end

    k245 = zeros(66,114,151); %did this year have a killing freeze? (y/n)
    k370 = zeros(66,114,151);
    k585 = zeros(66,114,151);

    hk245 = zeros(66,114,151); %did this year have a hybid killing freeze? (y/n)
    hk370 = zeros(66,114,151);
    hk585 = zeros(66,114,151);

    ck245 = zeros(66,114,151); %did this year have a hardy hybrid killing freeze? (y/n)
    ck370 = zeros(66,114,151);
    ck585 = zeros(66,114,151);
    
    %non bias-corrected plant hardiness

    % current_day = datetime(1950,10,1);
    % T = 1;
    % jd = 1;
    % 
    % for t = 274:55059
    %     for i = 1:66
    %         for j = 1:114
    %             if nt245(i,j,t) < ytmin(i,j,1,T)
    %                 ytmin(i,j,1,T) = nt245(i,j,t);
    %             end
    %             if nt370(i,j,t) < ytmin(i,j,2,T)
    %                 ytmin(i,j,2,T) = nt370(i,j,t);
    %             end
    %             if nt585(i,j,t) < ytmin(i,j,3,T)
    %                 ytmin(i,j,3,T) = nt585(i,j,t);
    %             end
    %         end
    %     end
    % 
    %     if month(current_day) == 9 && day(current_day) == 30
    %          T = T + 1;
    %                 disp(T)
    %          jd = 1;
    %     else 
    %          jd = jd + 1;
    %     end
    %     current_day = current_day + day(1);
    % end
    % no PRISM-based bias correction for journal article: methods not defensible enough
    %         current_day = datetime(1950,10,1);
    %         T = 1;
    %         jd = 1;
    % 
    %         for t = 274:55059
    %             nt245(:,:,t) = nt245(:,:,t) + bcs(:,:,month(current_day));
    %             nt370(:,:,t) = nt370(:,:,t) + bcs(:,:,month(current_day));
    %             nt585(:,:,t) = nt585(:,:,t) + bcs(:,:,month(current_day));
    % 
    %             current_day = current_day + day(1);
    %             if month(current_day) == 9 && day(current_day) == 30
    %                 T = T + 1;
    %                 % disp(T)
    %                 jd = 1;
    %             else 
    %                 jd = jd + 1;
    %             end
    %         end
    % 
    current_day = datetime(1950,10,1);
    T = 1;
    jd = 1;

    for t = 274:55059

        for i = 1:66
            for j = 1:114
                if k245(i,j,T) == 0
                    if nt245(i,j,t) < -22
                        k245(i,j,T) = 1;
                    elseif jd < 32 && nt245(i,j,t) < -12
                        k245(i,j,T) = 1;
                    elseif jd < 47 && nt245(i,j,t) < -15
                        k245(i,j,T) = 1;
                    elseif jd < 62 && nt245(i,j,t) < -18
                        k245(i,j,T) = 1;
                    elseif jd > 227 && nt245(i,j,t) < -2
                        k245(i,j,T) = 1;
                    end
                end
                if k370(i,j,T) == 0
                    if nt370(i,j,t) < -22
                        k370(i,j,T) = 1;
                    elseif jd < 32 && nt370(i,j,t) < -12
                        k370(i,j,T) = 1;
                    elseif jd < 47 && nt370(i,j,t) < -15
                        k370(i,j,T) = 1;
                    elseif jd < 62 && nt370(i,j,t) < -18
                        k370(i,j,T) = 1;
                    elseif jd > 227 && nt370(i,j,t) < -2
                        k370(i,j,T) = 1;
                    end
                end
                if k585(i,j,T) == 0
                    if nt585(i,j,t) < -22
                        k585(i,j,T) = 1;
                    elseif jd < 32 && nt585(i,j,t) < -12
                        k585(i,j,T) = 1;
                    elseif jd < 47 && nt585(i,j,t) < -15
                        k585(i,j,T) = 1;
                    elseif jd < 62 && nt585(i,j,t) < -18
                        k585(i,j,T) = 1;
                    elseif jd > 227 && nt585(i,j,t) < -2
                        k585(i,j,T) = 1;
                    end
                end

                if hk245(i,j,T) == 0
                    if nt245(i,j,t) < -25
                        hk245(i,j,T) = 1;
                    elseif jd < 32 && nt245(i,j,t) < -14
                        hk245(i,j,T) = 1;
                    elseif jd < 47 && nt245(i,j,t) < -18
                        hk245(i,j,T) = 1;
                    elseif jd < 62 && nt245(i,j,t) < -22
                        hk245(i,j,T) = 1;
                    elseif jd > 227 && nt245(i,j,t) < -2
                        hk245(i,j,T) = 1;
                    end
                end
                if hk370(i,j,T) == 0
                    if nt370(i,j,t) < -25
                        hk370(i,j,T) = 1;
                    elseif jd < 32 && nt370(i,j,t) < -14
                        hk370(i,j,T) = 1;
                    elseif jd < 47 && nt370(i,j,t) < -18
                        hk370(i,j,T) = 1;
                    elseif jd < 62 && nt370(i,j,t) < -22
                        hk370(i,j,T) = 1;
                    elseif jd > 227 && nt370(i,j,t) < -2
                        hk370(i,j,T) = 1;
                    end
                end
                if hk585(i,j,T) == 0
                    if nt585(i,j,t) < -25
                        hk585(i,j,T) = 1;
                    elseif jd < 32 && nt585(i,j,t) < -14
                        hk585(i,j,T) = 1;
                    elseif jd < 47 && nt585(i,j,t) < -18
                        hk585(i,j,T) = 1;
                    elseif jd < 62 && nt585(i,j,t) < -22
                        hk585(i,j,T) = 1;
                    elseif jd > 227 && nt585(i,j,t) < -2
                        hk585(i,j,T) = 1;
                    end
                end

                if ck245(i,j,T) == 0
                    if nt245(i,j,t) < -30
                        ck245(i,j,T) = 1;
                    elseif jd < 32 && nt245(i,j,t) < -16
                        ck245(i,j,T) = 1;
                    elseif jd < 47 && nt245(i,j,t) < -21
                        ck245(i,j,T) = 1;
                    elseif jd < 62 && nt245(i,j,t) < -26
                        ck245(i,j,T) = 1;
                    elseif jd > 227 && nt245(i,j,t) < -2
                        ck245(i,j,T) = 1;
                    end
                end
                if ck370(i,j,T) == 0
                    if nt370(i,j,t) < -30
                        ck370(i,j,T) = 1;
                    elseif jd < 32 && nt370(i,j,t) < -16
                        ck370(i,j,T) = 1;
                    elseif jd < 47 && nt370(i,j,t) < -21
                        ck370(i,j,T) = 1;
                    elseif jd < 62 && nt370(i,j,t) < -26
                        ck370(i,j,T) = 1;
                    elseif jd > 227 && nt370(i,j,t) < -2
                        ck370(i,j,T) = 1;
                    end
                end
                if ck585(i,j,T) == 0
                    if nt585(i,j,t) < -30
                        ck585(i,j,T) = 1;
                    elseif jd < 32 && nt585(i,j,t) < -16
                        ck585(i,j,T) = 1;
                    elseif jd < 47 && nt585(i,j,t) < -21
                        ck585(i,j,T) = 1;
                    elseif jd < 62 && nt585(i,j,t) < -26
                        ck585(i,j,T) = 1;
                    elseif jd > 227 && nt585(i,j,t) < -2
                        ck585(i,j,T) = 1;
                    end
                end
            end
        end

        current_day = current_day + day(1);
        if month(current_day) == 9 && day(current_day) == 30
            T = T + 1;
            disp(T)
            jd = 1;
        else 
            jd = jd + 1;
        end
    end

    for i = 1:66
        for j = 1:114
            kavN(i,j,k) = mean(k245(i,j,21:50));

            kavM(i,j,1,k) = mean(k245(i,j,84:113));
            kavM(i,j,2,k) = mean(k370(i,j,84:113));
            kavM(i,j,3,k) = mean(k585(i,j,84:113));

            kavL(i,j,1,k) = mean(k245(i,j,121:150));
            kavL(i,j,2,k) = mean(k370(i,j,121:150));
            kavL(i,j,3,k) = mean(k585(i,j,121:150));

            hkavN(i,j,k) = mean(hk245(i,j,21:50));

            hkavM(i,j,1,k) = mean(hk245(i,j,84:113));
            hkavM(i,j,2,k) = mean(hk370(i,j,84:113));
            hkavM(i,j,3,k) = mean(hk585(i,j,84:113));

            hkavL(i,j,1,k) = mean(hk245(i,j,121:150));
            hkavL(i,j,2,k) = mean(hk370(i,j,121:150));
            hkavL(i,j,3,k) = mean(hk585(i,j,121:150));

            ckavN(i,j,k) = mean(ck245(i,j,21:50));

            ckavM(i,j,1,k) = mean(ck245(i,j,84:113));
            ckavM(i,j,2,k) = mean(ck370(i,j,84:113));
            ckavM(i,j,3,k) = mean(ck585(i,j,84:113));

            ckavL(i,j,1,k) = mean(ck245(i,j,121:150));
            ckavL(i,j,2,k) = mean(ck370(i,j,121:150));
            ckavL(i,j,3,k) = mean(ck585(i,j,121:150));

            for t = 1:151
                tkav(i,j,t,1,1) = tkav(i,j,t,1,1) + k245(i,j,t)./18;
                tkav(i,j,t,2,1) = tkav(i,j,t,2,1) + k370(i,j,t)./18;
                tkav(i,j,t,3,1) = tkav(i,j,t,3,1) + k585(i,j,t)./18;

                tkav(i,j,t,1,2) = tkav(i,j,t,1,2) + hk245(i,j,t)./18;
                tkav(i,j,t,2,2) = tkav(i,j,t,2,2) + hk370(i,j,t)./18;
                tkav(i,j,t,3,2) = tkav(i,j,t,3,2) + hk585(i,j,t)./18;

                tkav(i,j,t,1,3) = tkav(i,j,t,1,2) + ck245(i,j,t)./18;
                tkav(i,j,t,2,3) = tkav(i,j,t,2,2) + ck370(i,j,t)./18;
                tkav(i,j,t,3,3) = tkav(i,j,t,3,2) + ck585(i,j,t)./18;
            end
        end
    end

    disp(k)
end

m

%another sanity check
% figure; ax = usamap([36.6 41.4],[-109.4 -101.6]);
% pcolorm(lat,lon,squeeze(nt585(:,:,55000))-squeeze(nt245(:,:,55000)))
% colorbar
% geoshow(counties,'facecolor','none')
% 
% figure; plot(squeeze(nt245(66,114,:)))
% hold on
% grid on
% plot(squeeze(nt370(66,114,:)))
% plot(squeeze(nt585(66,114,:)))
% legend('245','370','585')

mkavM = zeros(66,114,2);
mhkavM = zeros(66,114,2);
mckavM = zeros(66,114,2);

mkavL = zeros(66,114,2);
mhkavL = zeros(66,114,2);
mckavL = zeros(66,114,2);

for i = 1:66
    for j = 1:114
        for k = 1:2
            mkavM(i,j,k) = mean(kavM(i,j,k,:));
            mhkavM(i,j,k) = mean(hkavM(i,j,k,:));
            mckavM(i,j,k) = mean(ckavM(i,j,k,:));

            mkavL(i,j,k) = mean(kavL(i,j,k,:));
            mhkavL(i,j,k) = mean(hkavL(i,j,k,:));
            mckavL(i,j,k) = mean(ckavL(i,j,k,:));
        end
    end
end


%this timeseries look great! Now let's check for killing freezes by year:








%load my colormaps

load('H:/PRISM Data/PRISM_norms.mat','viridis_cmap');
load('H:/PRISM Data/PRISM_norms.mat','inferno_cmap');
load('H:/PRISM Data/PRISM_norms.mat','corrcmap');
load('H:/PRISM Data/PRISM_norms.mat','wdcmap');

figure; ax = usamap([36.6 41.4],[-109.4 -101.6]);
pcolorm(lat,lon,mkavN(:,:,1))
colorbar
colormap(flipud(viridis_cmap))
caxis([0 1])
geoshow(counties,'facecolor','none')
title({'Fraction of Water Years with at Least one';...
    'Low Temperature Injury Event 1971-2000'})
% 
figure; ax = usamap([36.6 41.4],[-109.4 -101.6]);
pcolorm(lat,lon,squeeze(kavL(:,:,2,1)))
colorbar
caxis([0 1])
colormap(flipud(viridis_cmap))
geoshow(counties,'facecolor','none')
title({'Fraction of Water Years with at Least one';...
    'Low Temperature Injury Event 2071-2100 ssp370 CNRM-CM6-1'})
% 
figure; ax = usamap([36.6 41.4],[-109.4 -101.6]);
pcolorm(lat,lon,squeeze(kavN(:,:,1)) - squeeze(kavL(:,:,2,1)))
colorbar
caxis([-1 1])
geoshow(counties,'facecolor','none')
colormap(corrcmap)
title({'Fraction of Water Years with at Least one';...
    'Low Temperature Injury Event';...
    '1981-2010 - 2071-2100 ssp370 CNRM-CM6-1'})

%What is the model mean fraction of LTIE years at medium and long
% %time horizons, and low, moderate, and high emission scenarios?

mkav = zeros(66,114,3,2,3); %model average LTIE fraction [lat x lon x ssp x time horizon x perenctile (20,50,80)]
rec = zeros(66,114,3,2,3); %recommended for grapes? (based on 80+% success rate
%in 50+% of models)
iqr = zeros(66,114,3,2); %difference in LTIE fraction between 75th percentile 
%model and 25th percentile model

%hybrids

hmkav = zeros(66,114,3,2,3); %model average LTIE fraction [lat x lon x ssp x time horizon x perenctile (20,50,80)]
hrec = zeros(66,114,3,2,3); %recommended for grapes? (based on 80+% success rate
%in 50+% of models)
hiqr = zeros(66,114,3,2); %difference in LTIE fraction between 75th percentile 
%model and 25th percentile model

%cold hardy hybrids

cmkav = zeros(66,114,3,2,3); %model average LTIE fraction [lat x lon x ssp x time horizon x perenctile (20,50,80)]
crec = zeros(66,114,3,2,3); %recommended for grapes? (based on 80+% success rate
%in 50+% of models)
ciqr = zeros(66,114,3,2); %difference in LTIE fraction between 75th percentile 
%model and 25th percentile model

for i = 1:66
    for j = 1:114
        for k = 1:3
            for m = 1:2
                if m == 1
                    mkav(i,j,k,m,1) = mean(kavM(i,j,k,:));
                    mkav(i,j,k,m,2) = prctile(kavM(i,j,k,:),80);
                    mkav(i,j,k,m,3) = prctile(kavM(i,j,k,:),20);
                    % iqr(i,j,k,m) = prctile(squeeze(kavM(i,j,k,:)),75) - ...
                    %     prctile(squeeze(kavM(i,j,k,:)),25);
                    if prctile(squeeze(kavM(i,j,k,:)),50) < 0.2
                        rec(i,j,k,m,1) = 1;
                    end
                    if prctile(squeeze(kavM(i,j,k,:)),80) < 0.2
                        rec(i,j,k,m,2) = 1;
                    end
                    if prctile(squeeze(kavM(i,j,k,:)),20) < 0.2
                        rec(i,j,k,m,3) = 1;
                    end

                    hmkav(i,j,k,m) = mean(hkavM(i,j,k,:));
                    hmkav(i,j,k,m,2) = prctile(hkavM(i,j,k,:),80);
                    hmkav(i,j,k,m,3) = prctile(hkavM(i,j,k,:),20);
                    % hiqr(i,j,k,m) = prctile(squeeze(hkavM(i,j,k,:)),75) - ...
                    %     prctile(squeeze(hkavM(i,j,k,:)),25);
                    if prctile(squeeze(hkavM(i,j,k,:)),50) < 0.2
                        hrec(i,j,k,m,1) = 1;
                    end
                    if prctile(squeeze(hkavM(i,j,k,:)),80) < 0.2
                        hrec(i,j,k,m,2) = 1;
                    end
                    if prctile(squeeze(hkavM(i,j,k,:)),20) < 0.2
                        hrec(i,j,k,m,3) = 1;
                    end

                    cmkav(i,j,k,m) = mean(ckavM(i,j,k,:));
                    cmkav(i,j,k,m,2) = prctile(ckavM(i,j,k,:),80);
                    cmkav(i,j,k,m,3) = prctile(ckavM(i,j,k,:),20);
                    % hiqr(i,j,k,m) = prctile(squeeze(ckavM(i,j,k,:)),75) - ...
                    %     prctile(squeeze(ckavM(i,j,k,:)),25);
                    if prctile(squeeze(ckavM(i,j,k,:)),50) < 0.2
                        crec(i,j,k,m,1) = 1;
                    end
                    if prctile(squeeze(ckavM(i,j,k,:)),80) < 0.2
                        crec(i,j,k,m,2) = 1;
                    end
                    if prctile(squeeze(ckavM(i,j,k,:)),20) < 0.2
                        crec(i,j,k,m,3) = 1;
                    end
                else
                    mkav(i,j,k,m) = mean(kavL(i,j,k,:));
                    mkav(i,j,k,m,2) = prctile(kavL(i,j,k,:),80);
                    mkav(i,j,k,m,3) = prctile(kavL(i,j,k,:),20);
                    % iqr(i,j,k,m) = prctile(squeeze(kavL(i,j,k,:)),75) - ...
                    %     prctile(squeeze(kavL(i,j,k,:)),25);
                    if prctile(squeeze(kavL(i,j,k,:)),50) < 0.2
                        rec(i,j,k,m,1) = 1;
                    end
                    if prctile(squeeze(kavL(i,j,k,:)),80) < 0.2
                        rec(i,j,k,m,2) = 1;
                    end
                    if prctile(squeeze(kavL(i,j,k,:)),20) < 0.2
                        rec(i,j,k,m,3) = 1;
                    end

                    hmkav(i,j,k,m) = mean(hkavL(i,j,k,:));
                    hmkav(i,j,k,m,2) = prctile(hkavL(i,j,k,:),80);
                    hmkav(i,j,k,m,3) = prctile(hkavL(i,j,k,:),20);
                    % hiqr(i,j,k,m) = prctile(squeeze(hkavL(i,j,k,:)),75) - ...
                    %     prctile(squeeze(hkavL(i,j,k,:)),25);
                    if prctile(squeeze(hkavL(i,j,k,:)),50) < 0.2
                        hrec(i,j,k,m,1) = 1;
                    end
                    if prctile(squeeze(hkavL(i,j,k,:)),80) < 0.2
                        hrec(i,j,k,m,2) = 1;
                    end
                    if prctile(squeeze(hkavL(i,j,k,:)),20) < 0.2
                        hrec(i,j,k,m,3) = 1;
                    end

                    cmkav(i,j,k,m) = mean(ckavL(i,j,k,:));
                    cmkav(i,j,k,m,2) = prctile(ckavL(i,j,k,:),80);
                    cmkav(i,j,k,m,3) = prctile(ckavL(i,j,k,:),20);
                    % hiqr(i,j,k,m) = prctile(squeeze(ckavL(i,j,k,:)),75) - ...
                    %     prctile(squeeze(ckavL(i,j,k,:)),25);
                    if prctile(squeeze(ckavL(i,j,k,:)),50) < 0.2
                        crec(i,j,k,m,1) = 1;
                    end
                    if prctile(squeeze(ckavL(i,j,k,:)),80) < 0.2
                        crec(i,j,k,m,2) = 1;
                    end
                    if prctile(squeeze(ckavL(i,j,k,:)),20) < 0.2
                        crec(i,j,k,m,3) = 1;
                    end
                end
            end
        end
    end
    disp(i)
end

orec = zeros(66,114,3,2,3); %overall recommendations [lat x lon x ssp x 
%time period x percentile(20,50,80)]

for i = 1:66
    for j = 1:114
        for k = 1:3
            for m = 1:2
                for n = 1:3
                    if rec(i,j,k,m,n) == 1
                        orec(i,j,k,m,n) = 3;
                    elseif hrec(i,j,k,m,n) == 1
                        orec(i,j,k,m,n) = 2;
                    elseif crec(i,j,k,m,n) == 1
                        orec(i,j,k,m,n) = 1;
                    end
                end
            end
        end
    end
end

%% Historical Baseline for LTIES

mkavN = zeros(66,114);
mhkavN = zeros(66,114);
mckavN = zeros(66,114);
 
for i = 1:66
    for j = 1:114
        mkavN(i,j) = mean(kavN(i,j,:));
        mhkavN(i,j) = mean(hkavN(i,j,:));
        mckavN(i,j) = mean(ckavN(i,j,:));
    end
end

orec_hist = zeros(66,114);

for i = 1:66
    for j = 1:114
        if mkavN(i,j) < 0.2
            orec_hist(i,j) = 3;
        elseif mhkavN(i,j) < 0.2 
            orec_hist(i,j) = 2;
        elseif mckavN(i,j) < 0.2
            orec_hist(i,j) = 1;
        end
    end
end

cmpsky = sky;
mod_sky = ones(256,3);
mod_sky(30:256,:) = cmpsky(30:256,:);

%% Mean 

h = figure; 
sgtitle('CMIP6 Estimated Mean Fraction of LTIE Years (1971-2000)')
h.Position = [657 174 1020 749];
subplot(221), ax1 = usamap([36.6 41.4],[-109.4 -101.6]);
pos = [0.05	0.51 0.44 0.39];
    set(gca, 'Position', pos)
pcolorm(lat,lon,mkavN)
colorbar
clim([0 1])
geoshow(counties,'facecolor','none')
colormap(ax1,flipud(viridis_cmap))
geoshow(counties,'facecolor','none')
text(-0.1, -0.035, '(a)', 'Units', 'Normalized', 'VerticalAlignment',...
        'Top', 'HorizontalAlignment', 'Left', 'FontSize', 12, 'FontWeight', 'bold');
title('European Cultivars')

subplot(222), ax2 = usamap([36.6 41.4],[-109.4 -101.6]);
pos = [0.55	0.51 0.44 0.39];
    set(gca, 'Position', pos)
pcolorm(lat,lon,mhkavN)
colorbar
clim([0 1])
geoshow(counties,'facecolor','none')
colormap(ax2,flipud(viridis_cmap))
geoshow(counties,'facecolor','none')
text(-0.1, -0.035, '(b)', 'Units', 'Normalized', 'VerticalAlignment',...
        'Top', 'HorizontalAlignment', 'Left', 'FontSize', 12, 'FontWeight', 'bold');
title('Medium Interspecific Cultivars')

subplot(223), ax3 = usamap([36.6 41.4],[-109.4 -101.6]);
pos = [0.05	0.05 0.44 0.39];
    set(gca, 'Position', pos)
pcolorm(lat,lon,mckavN)
colorbar
clim([0 1])
geoshow(counties,'facecolor','none')
colormap(ax3,flipud(viridis_cmap))
geoshow(counties,'facecolor','none')
text(-0.1, -0.035, '(c)', 'Units', 'Normalized', 'VerticalAlignment',...
        'Top', 'HorizontalAlignment', 'Left', 'FontSize', 12, 'FontWeight', 'bold');
title('Hardy Interspecific Cultivars')

subplot(224), ax4 = usamap([36.6 41.4],[-109.4 -101.6]);
pos = [0.55 0.05 0.44 0.39];
    set(gca, 'Position', pos)
pcolorm(lat,lon,orec_hist)
clim([0 3])
geoshow(counties,'facecolor','none')
cmpsky = colormap(ax4,mod_sky);
geoshow(counties,'facecolor','none')
text(-0.1, -0.035, '(d)', 'Units', 'Normalized', 'VerticalAlignment',...
        'Top', 'HorizontalAlignment', 'Left', 'FontSize', 12, 'FontWeight', 'bold');
title('Suitability by Grape Type (1971-2000)')
saveas(gcf,'GrapesPaper1.png')
close all

%ssp 245 
% 2035-2064

h = figure; 
sgtitle('CMIP6 Estimated Mean Fraction of LTIE Years (ssp 245, 2035-2064)')
h.Position = [657 174 1020 749];
subplot(221), ax1 = usamap([36.6 41.4],[-109.4 -101.6]);
pos = [0.05	0.51 0.44 0.39];
    set(gca, 'Position', pos)
pcolorm(lat,lon,squeeze(mkav(:,:,1,1,1)))
colorbar
clim([0 1])
geoshow(counties,'facecolor','none')
colormap(flipud(viridis_cmap))
geoshow(counties,'facecolor','none')
text(-0.1, -0.035, '(a)', 'Units', 'Normalized', 'VerticalAlignment',...
        'Top', 'HorizontalAlignment', 'Left', 'FontSize', 12, 'FontWeight', 'bold');
title('European Cultivars')

subplot(222), ax2 = usamap([36.6 41.4],[-109.4 -101.6]);
pos = [0.55	0.51 0.44 0.39];
    set(gca, 'Position', pos)
pcolorm(lat,lon,squeeze(hmkav(:,:,1,1,1)))
colorbar
clim([0 1])
geoshow(counties,'facecolor','none')
colormap(flipud(viridis_cmap))
geoshow(counties,'facecolor','none')
text(-0.1, -0.035, '(b)', 'Units', 'Normalized', 'VerticalAlignment',...
        'Top', 'HorizontalAlignment', 'Left', 'FontSize', 12, 'FontWeight', 'bold');
title('Medium Interspecific Cultivars')

subplot(223), ax3 = usamap([36.6 41.4],[-109.4 -101.6]);
pos = [0.05	0.05 0.44 0.39];
    set(gca, 'Position', pos)
pcolorm(lat,lon,squeeze(cmkav(:,:,1,1,1)))
colorbar
clim([0 1])
geoshow(counties,'facecolor','none')
colormap(flipud(viridis_cmap))
geoshow(counties,'facecolor','none')
text(-0.1, -0.035, '(c)', 'Units', 'Normalized', 'VerticalAlignment',...
        'Top', 'HorizontalAlignment', 'Left', 'FontSize', 12, 'FontWeight', 'bold');
title('Hardy Interspecific Cultivars')

subplot(224), ax4 = usamap([36.6 41.4],[-109.4 -101.6]);
pos = [0.55 0.05 0.44 0.39];
    set(gca, 'Position', pos)
pcolorm(lat,lon,squeeze(orec(:,:,1,1,1)))
clim([0 3])
geoshow(counties,'facecolor','none')
colormap(ax4,mod_sky)
geoshow(counties,'facecolor','none')
text(-0.1, -0.035, '(d)', 'Units', 'Normalized', 'VerticalAlignment',...
        'Top', 'HorizontalAlignment', 'Left', 'FontSize', 12, 'FontWeight', 'bold');
title('Suitability by Grape Type')
saveas(gcf,'GrapesPaper2.png')
close all

% 2071-2100

h = figure; 
sgtitle('CMIP6 Estimated Mean Fraction of LTIE Years (ssp 245, 2071-2100)')
h.Position = [657 174 1020 749];
subplot(221), ax1 = usamap([36.6 41.4],[-109.4 -101.6]);
pos = [0.05	0.51 0.44 0.39];
    set(gca, 'Position', pos)
pcolorm(lat,lon,squeeze(mkav(:,:,1,2,1)))
colorbar
clim([0 1])
geoshow(counties,'facecolor','none')
colormap(flipud(viridis_cmap))
geoshow(counties,'facecolor','none')
text(-0.1, -0.035, '(a)', 'Units', 'Normalized', 'VerticalAlignment',...
        'Top', 'HorizontalAlignment', 'Left', 'FontSize', 12, 'FontWeight', 'bold');
title('European Cultivars')

subplot(222), ax2 = usamap([36.6 41.4],[-109.4 -101.6]);
pos = [0.55	0.51 0.44 0.39];
    set(gca, 'Position', pos)
pcolorm(lat,lon,squeeze(hmkav(:,:,1,2,1)))
colorbar
clim([0 1])
geoshow(counties,'facecolor','none')
colormap(flipud(viridis_cmap))
geoshow(counties,'facecolor','none')
text(-0.1, -0.035, '(b)', 'Units', 'Normalized', 'VerticalAlignment',...
        'Top', 'HorizontalAlignment', 'Left', 'FontSize', 12, 'FontWeight', 'bold');
title('Medium Interspecific Cultivars')

subplot(223), ax3 = usamap([36.6 41.4],[-109.4 -101.6]);
pos = [0.05	0.05 0.44 0.39];
    set(gca, 'Position', pos)
pcolorm(lat,lon,squeeze(cmkav(:,:,1,2,1)))
colorbar
clim([0 1])
geoshow(counties,'facecolor','none')
colormap(flipud(viridis_cmap))
geoshow(counties,'facecolor','none')
text(-0.1, -0.035, '(c)', 'Units', 'Normalized', 'VerticalAlignment',...
        'Top', 'HorizontalAlignment', 'Left', 'FontSize', 12, 'FontWeight', 'bold');
title('Hardy Interspecific Cultivars')

subplot(224), ax4 = usamap([36.6 41.4],[-109.4 -101.6]);
pos = [0.55 0.05 0.44 0.39];
    set(gca, 'Position', pos)
pcolorm(lat,lon,squeeze(orec(:,:,1,2,1)))
clim([0 3])
geoshow(counties,'facecolor','none')
colormap(ax4,mod_sky)
geoshow(counties,'facecolor','none')
text(-0.1, -0.035, '(d)', 'Units', 'Normalized', 'VerticalAlignment',...
        'Top', 'HorizontalAlignment', 'Left', 'FontSize', 12, 'FontWeight', 'bold');
title('Suitability by Grape Type')
saveas(gcf,'GrapesPaper3.png')
close all

%ssp370
% 2035-2064

h = figure; 
sgtitle('CMIP6 Estimated Mean Fraction of LTIE Years (ssp 370, 2035-2064)')
h.Position = [657 174 1020 749];
subplot(221), ax1 = usamap([36.6 41.4],[-109.4 -101.6]);
pos = [0.05	0.51 0.44 0.39];
    set(gca, 'Position', pos)
pcolorm(lat,lon,squeeze(mkav(:,:,2,1,1)))
colorbar
clim([0 1])
geoshow(counties,'facecolor','none')
colormap(flipud(viridis_cmap))
geoshow(counties,'facecolor','none')
text(-0.1, -0.035, '(a)', 'Units', 'Normalized', 'VerticalAlignment',...
        'Top', 'HorizontalAlignment', 'Left', 'FontSize', 12, 'FontWeight', 'bold');
title('European Cultivars')

subplot(222), ax2 = usamap([36.6 41.4],[-109.4 -101.6]);
pos = [0.55	0.51 0.44 0.39];
    set(gca, 'Position', pos)
pcolorm(lat,lon,squeeze(hmkav(:,:,2,1,1)))
colorbar
clim([0 1])
geoshow(counties,'facecolor','none')
colormap(flipud(viridis_cmap))
geoshow(counties,'facecolor','none')
text(-0.1, -0.035, '(b)', 'Units', 'Normalized', 'VerticalAlignment',...
        'Top', 'HorizontalAlignment', 'Left', 'FontSize', 12, 'FontWeight', 'bold');
title('Medium Interspecific Cultivars')

subplot(223), ax3 = usamap([36.6 41.4],[-109.4 -101.6]);
pos = [0.05	0.05 0.44 0.39];
    set(gca, 'Position', pos)
pcolorm(lat,lon,squeeze(cmkav(:,:,2,1,1)))
colorbar
clim([0 1])
geoshow(counties,'facecolor','none')
colormap(flipud(viridis_cmap))
geoshow(counties,'facecolor','none')
text(-0.1, -0.035, '(c)', 'Units', 'Normalized', 'VerticalAlignment',...
        'Top', 'HorizontalAlignment', 'Left', 'FontSize', 12, 'FontWeight', 'bold');
title('Hardy Interspecific Cultivars')

subplot(224), ax4 = usamap([36.6 41.4],[-109.4 -101.6]);
pos = [0.55 0.05 0.44 0.39];
    set(gca, 'Position', pos)
pcolorm(lat,lon,squeeze(orec(:,:,2,1,1)))
clim([0 3])
geoshow(counties,'facecolor','none')
colormap(ax4,mod_sky)
geoshow(counties,'facecolor','none')
text(-0.1, -0.035, '(d)', 'Units', 'Normalized', 'VerticalAlignment',...
        'Top', 'HorizontalAlignment', 'Left', 'FontSize', 12, 'FontWeight', 'bold');
title('Suitability by Grape Type')
saveas(gcf,'GrapesPaper4.png')
close all

% 2071-2100

h = figure; 
sgtitle('CMIP6 Estimated Mean Fraction of LTIE Years (ssp 370, 2071-2100)')
h.Position = [657 174 1020 749];
subplot(221), ax1 = usamap([36.6 41.4],[-109.4 -101.6]);
pos = [0.05	0.51 0.44 0.39];
    set(gca, 'Position', pos)
pcolorm(lat,lon,squeeze(mkav(:,:,2,2,1)))
colorbar
clim([0 1])
geoshow(counties,'facecolor','none')
colormap(flipud(viridis_cmap))
geoshow(counties,'facecolor','none')
text(-0.1, -0.035, '(a)', 'Units', 'Normalized', 'VerticalAlignment',...
        'Top', 'HorizontalAlignment', 'Left', 'FontSize', 12, 'FontWeight', 'bold');
title('European Cultivars')

subplot(222), ax2 = usamap([36.6 41.4],[-109.4 -101.6]);
pos = [0.55	0.51 0.44 0.39];
    set(gca, 'Position', pos)
pcolorm(lat,lon,squeeze(hmkav(:,:,2,2,1)))
colorbar
clim([0 1])
geoshow(counties,'facecolor','none')
colormap(flipud(viridis_cmap))
geoshow(counties,'facecolor','none')
text(-0.1, -0.035, '(b)', 'Units', 'Normalized', 'VerticalAlignment',...
        'Top', 'HorizontalAlignment', 'Left', 'FontSize', 12, 'FontWeight', 'bold');
title('Medium Interspecific Cultivars')

subplot(223), ax3 = usamap([36.6 41.4],[-109.4 -101.6]);
pos = [0.05	0.05 0.44 0.39];
    set(gca, 'Position', pos)
pcolorm(lat,lon,squeeze(cmkav(:,:,2,2,1)))
colorbar
clim([0 1])
geoshow(counties,'facecolor','none')
colormap(flipud(viridis_cmap))
geoshow(counties,'facecolor','none')
text(-0.1, -0.035, '(c)', 'Units', 'Normalized', 'VerticalAlignment',...
        'Top', 'HorizontalAlignment', 'Left', 'FontSize', 12, 'FontWeight', 'bold');
title('Hardy Interspecific Cultivars')

subplot(224), ax4 = usamap([36.6 41.4],[-109.4 -101.6]);
pos = [0.55 0.05 0.44 0.39];
    set(gca, 'Position', pos)
pcolorm(lat,lon,squeeze(orec(:,:,2,2,1)))
clim([0 3])
geoshow(counties,'facecolor','none')
colormap(ax4,mod_sky)
geoshow(counties,'facecolor','none')
text(-0.1, -0.035, '(d)', 'Units', 'Normalized', 'VerticalAlignment',...
        'Top', 'HorizontalAlignment', 'Left', 'FontSize', 12, 'FontWeight', 'bold');
title('Suitability by Grape Type')
saveas(gcf,'GrapesPaper5.png')
close all

%ssp585 
% 2035-2064

h = figure; 
sgtitle('CMIP6 Estimated Mean Fraction of LTIE Years (ssp 585, 2035-2064)')
h.Position = [657 174 1020 749];
subplot(221), ax1 = usamap([36.6 41.4],[-109.4 -101.6]);
pos = [0.05	0.51 0.44 0.39];
    set(gca, 'Position', pos)
pcolorm(lat,lon,squeeze(mkav(:,:,3,1,1)))
colorbar
clim([0 1])
geoshow(counties,'facecolor','none')
colormap(flipud(viridis_cmap))
geoshow(counties,'facecolor','none')
text(-0.1, -0.035, '(a)', 'Units', 'Normalized', 'VerticalAlignment',...
        'Top', 'HorizontalAlignment', 'Left', 'FontSize', 12, 'FontWeight', 'bold');
title('European Varieties')

subplot(222), ax2 = usamap([36.6 41.4],[-109.4 -101.6]);
pos = [0.55	0.51 0.44 0.39];
    set(gca, 'Position', pos)
pcolorm(lat,lon,squeeze(hmkav(:,:,3,1,1)))
colorbar
clim([0 1])
geoshow(counties,'facecolor','none')
colormap(flipud(viridis_cmap))
geoshow(counties,'facecolor','none')
text(-0.1, -0.035, '(b)', 'Units', 'Normalized', 'VerticalAlignment',...
        'Top', 'HorizontalAlignment', 'Left', 'FontSize', 12, 'FontWeight', 'bold');
title('Mixed Cultivars')

subplot(223), ax3 = usamap([36.6 41.4],[-109.4 -101.6]);
pos = [0.05	0.05 0.44 0.39];
    set(gca, 'Position', pos)
pcolorm(lat,lon,squeeze(cmkav(:,:,3,1,1)))
colorbar
clim([0 1])
geoshow(counties,'facecolor','none')
colormap(flipud(viridis_cmap))
geoshow(counties,'facecolor','none')
text(-0.1, -0.035, '(c)', 'Units', 'Normalized', 'VerticalAlignment',...
        'Top', 'HorizontalAlignment', 'Left', 'FontSize', 12, 'FontWeight', 'bold');
title('Hardy Mixed Cultivars')

subplot(224), ax4 = usamap([36.6 41.4],[-109.4 -101.6]);
pos = [0.55 0.05 0.44 0.39];
    set(gca, 'Position', pos)
pcolorm(lat,lon,squeeze(orec(:,:,3,1,1)))
clim([0 3])
geoshow(counties,'facecolor','none')
colormap(ax4,mod_sky)
geoshow(counties,'facecolor','none')
text(-0.1, -0.035, '(d)', 'Units', 'Normalized', 'VerticalAlignment',...
        'Top', 'HorizontalAlignment', 'Left', 'FontSize', 12, 'FontWeight', 'bold');
title('Suitability by Grape Type')
saveas(gcf,'GrapesPaper6.png')
close all

% 2071-2100

h = figure; 
sgtitle('CMIP6 Estimated Mean Fraction of LTIE Years (ssp 585, 2071-2100)')
h.Position = [657 174 1020 749];
subplot(221), ax1 = usamap([36.6 41.4],[-109.4 -101.6]);
pos = [0.05	0.51 0.44 0.39];
    set(gca, 'Position', pos)
pcolorm(lat,lon,squeeze(mkav(:,:,3,2,1)))
colorbar
clim([0 1])
geoshow(counties,'facecolor','none')
colormap(flipud(viridis_cmap))
geoshow(counties,'facecolor','none')
text(-0.1, -0.035, '(a)', 'Units', 'Normalized', 'VerticalAlignment',...
        'Top', 'HorizontalAlignment', 'Left', 'FontSize', 12, 'FontWeight', 'bold');
title('European Varieties')

subplot(222), ax2 = usamap([36.6 41.4],[-109.4 -101.6]);
pos = [0.55	0.51 0.44 0.39];
    set(gca, 'Position', pos)
pcolorm(lat,lon,squeeze(hmkav(:,:,3,2,1)))
colorbar
clim([0 1])
geoshow(counties,'facecolor','none')
colormap(flipud(viridis_cmap))
geoshow(counties,'facecolor','none')
text(-0.1, -0.035, '(b)', 'Units', 'Normalized', 'VerticalAlignment',...
        'Top', 'HorizontalAlignment', 'Left', 'FontSize', 12, 'FontWeight', 'bold');
title('Mixed Cultivars')

subplot(223), ax3 = usamap([36.6 41.4],[-109.4 -101.6]);
pos = [0.05	0.05 0.44 0.39];
    set(gca, 'Position', pos)
pcolorm(lat,lon,squeeze(cmkav(:,:,3,2,1)))
colorbar
clim([0 1])
geoshow(counties,'facecolor','none')
colormap(flipud(viridis_cmap))
geoshow(counties,'facecolor','none')
text(-0.1, -0.035, '(c)', 'Units', 'Normalized', 'VerticalAlignment',...
        'Top', 'HorizontalAlignment', 'Left', 'FontSize', 12, 'FontWeight', 'bold');
title('Hardy Mixed Cultivars')

subplot(224), ax4 = usamap([36.6 41.4],[-109.4 -101.6]);
pos = [0.55 0.05 0.44 0.39];
    set(gca, 'Position', pos)
pcolorm(lat,lon,squeeze(orec(:,:,3,2,1)))
clim([0 3])
geoshow(counties,'facecolor','none')
colormap(ax4,mod_sky)
geoshow(counties,'facecolor','none')
text(-0.1, -0.035, '(d)', 'Units', 'Normalized', 'VerticalAlignment',...
        'Top', 'HorizontalAlignment', 'Left', 'FontSize', 12, 'FontWeight', 'bold');
title('Suitability by Grape Type')
saveas(gcf,'GrapesPaper7.png')
close all

%% 80th percentile

%ssp 245 
% 2035-2064

h = figure; 
sgtitle('CMIP6 Estimated 80th Percentile Fraction of LTIE Years (ssp 245, 2035-2064)')
h.Position = [657 174 1020 749];
subplot(221), ax1 = usamap([36.6 41.4],[-109.4 -101.6]);
pos = [0.05	0.51 0.44 0.39];
    set(gca, 'Position', pos)
pcolorm(lat,lon,squeeze(mkav(:,:,1,1,2)))
colorbar
clim([0 1])
geoshow(counties,'facecolor','none')
colormap(flipud(viridis_cmap))
geoshow(counties,'facecolor','none')
text(-0.1, -0.035, '(a)', 'Units', 'Normalized', 'VerticalAlignment',...
        'Top', 'HorizontalAlignment', 'Left', 'FontSize', 12, 'FontWeight', 'bold');
title('European Varieties')

subplot(222), ax2 = usamap([36.6 41.4],[-109.4 -101.6]);
pos = [0.55	0.51 0.44 0.39];
    set(gca, 'Position', pos)
pcolorm(lat,lon,squeeze(hmkav(:,:,1,1,2)))
colorbar
clim([0 1])
geoshow(counties,'facecolor','none')
colormap(flipud(viridis_cmap))
geoshow(counties,'facecolor','none')
text(-0.1, -0.035, '(b)', 'Units', 'Normalized', 'VerticalAlignment',...
        'Top', 'HorizontalAlignment', 'Left', 'FontSize', 12, 'FontWeight', 'bold');
title('Mixed Cultivars')

subplot(223), ax3 = usamap([36.6 41.4],[-109.4 -101.6]);
pos = [0.05	0.05 0.44 0.39];
    set(gca, 'Position', pos)
pcolorm(lat,lon,squeeze(cmkav(:,:,1,1,2)))
colorbar
clim([0 1])
geoshow(counties,'facecolor','none')
colormap(flipud(viridis_cmap))
geoshow(counties,'facecolor','none')
text(-0.1, -0.035, '(c)', 'Units', 'Normalized', 'VerticalAlignment',...
        'Top', 'HorizontalAlignment', 'Left', 'FontSize', 12, 'FontWeight', 'bold');
title('Hardy Mixed Cultivars')

subplot(224), ax4 = usamap([36.6 41.4],[-109.4 -101.6]);
pos = [0.55 0.05 0.44 0.39];
    set(gca, 'Position', pos)
pcolorm(lat,lon,squeeze(orec(:,:,1,1,2)))
clim([0 3])
geoshow(counties,'facecolor','none')
colormap(ax4,'sky')
geoshow(counties,'facecolor','none')
text(-0.1, -0.035, '(d)', 'Units', 'Normalized', 'VerticalAlignment',...
        'Top', 'HorizontalAlignment', 'Left', 'FontSize', 12, 'FontWeight', 'bold');
title('Suitability by Grape Type')
saveas(gcf,'GrapesPaper8.png')
close all

% 2071-2100

h = figure; 
sgtitle('CMIP6 Estimated 80th Percentile Fraction of LTIE Years (ssp 245, 2071-2100)')
h.Position = [657 174 1020 749];
subplot(221), ax1 = usamap([36.6 41.4],[-109.4 -101.6]);
pos = [0.05	0.51 0.44 0.39];
    set(gca, 'Position', pos)
pcolorm(lat,lon,squeeze(mkav(:,:,1,2,2)))
colorbar
clim([0 1])
geoshow(counties,'facecolor','none')
colormap(flipud(viridis_cmap))
geoshow(counties,'facecolor','none')
text(-0.1, -0.035, '(a)', 'Units', 'Normalized', 'VerticalAlignment',...
        'Top', 'HorizontalAlignment', 'Left', 'FontSize', 12, 'FontWeight', 'bold');
title('European Varieties')

subplot(222), ax2 = usamap([36.6 41.4],[-109.4 -101.6]);
pos = [0.55	0.51 0.44 0.39];
    set(gca, 'Position', pos)
pcolorm(lat,lon,squeeze(hmkav(:,:,1,2,2)))
colorbar
clim([0 1])
geoshow(counties,'facecolor','none')
colormap(flipud(viridis_cmap))
geoshow(counties,'facecolor','none')
text(-0.1, -0.035, '(b)', 'Units', 'Normalized', 'VerticalAlignment',...
        'Top', 'HorizontalAlignment', 'Left', 'FontSize', 12, 'FontWeight', 'bold');
title('Mixed Cultivars')

subplot(223), ax3 = usamap([36.6 41.4],[-109.4 -101.6]);
pos = [0.05	0.05 0.44 0.39];
    set(gca, 'Position', pos)
pcolorm(lat,lon,squeeze(cmkav(:,:,1,2,2)))
colorbar
clim([0 1])
geoshow(counties,'facecolor','none')
colormap(flipud(viridis_cmap))
geoshow(counties,'facecolor','none')
text(-0.1, -0.035, '(c)', 'Units', 'Normalized', 'VerticalAlignment',...
        'Top', 'HorizontalAlignment', 'Left', 'FontSize', 12, 'FontWeight', 'bold');
title('Hardy Mixed Cultivars')

subplot(224), ax4 = usamap([36.6 41.4],[-109.4 -101.6]);
pos = [0.55 0.05 0.44 0.39];
    set(gca, 'Position', pos)
pcolorm(lat,lon,squeeze(orec(:,:,1,2,2)))
clim([0 3])
geoshow(counties,'facecolor','none')
colormap(ax4,'sky')
geoshow(counties,'facecolor','none')
text(-0.1, -0.035, '(d)', 'Units', 'Normalized', 'VerticalAlignment',...
        'Top', 'HorizontalAlignment', 'Left', 'FontSize', 12, 'FontWeight', 'bold');
title('Suitability by Grape Type')
saveas(gcf,'GrapesPaper9.png')
close all

%ssp370 
% 2035-2064

h = figure; 
sgtitle('CMIP6 Estimated 80th Percentile Fraction of LTIE Years (ssp 370, 2035-2064)')
h.Position = [657 174 1020 749];
subplot(221), ax1 = usamap([36.6 41.4],[-109.4 -101.6]);
pos = [0.05	0.51 0.44 0.39];
    set(gca, 'Position', pos)
pcolorm(lat,lon,squeeze(mkav(:,:,2,1,2)))
colorbar
clim([0 1])
geoshow(counties,'facecolor','none')
colormap(flipud(viridis_cmap))
geoshow(counties,'facecolor','none')
text(-0.1, -0.035, '(a)', 'Units', 'Normalized', 'VerticalAlignment',...
        'Top', 'HorizontalAlignment', 'Left', 'FontSize', 12, 'FontWeight', 'bold');
title('European Varieties')

subplot(222), ax2 = usamap([36.6 41.4],[-109.4 -101.6]);
pos = [0.55	0.51 0.44 0.39];
    set(gca, 'Position', pos)
pcolorm(lat,lon,squeeze(hmkav(:,:,2,1,2)))
colorbar
clim([0 1])
geoshow(counties,'facecolor','none')
colormap(flipud(viridis_cmap))
geoshow(counties,'facecolor','none')
text(-0.1, -0.035, '(b)', 'Units', 'Normalized', 'VerticalAlignment',...
        'Top', 'HorizontalAlignment', 'Left', 'FontSize', 12, 'FontWeight', 'bold');
title('Mixed Cultivars')

subplot(223), ax3 = usamap([36.6 41.4],[-109.4 -101.6]);
pos = [0.05	0.05 0.44 0.39];
    set(gca, 'Position', pos)
pcolorm(lat,lon,squeeze(cmkav(:,:,2,1,2)))
colorbar
clim([0 1])
geoshow(counties,'facecolor','none')
colormap(flipud(viridis_cmap))
geoshow(counties,'facecolor','none')
text(-0.1, -0.035, '(c)', 'Units', 'Normalized', 'VerticalAlignment',...
        'Top', 'HorizontalAlignment', 'Left', 'FontSize', 12, 'FontWeight', 'bold');
title('Hardy Mixed Cultivars')

subplot(224), ax4 = usamap([36.6 41.4],[-109.4 -101.6]);
pos = [0.55 0.05 0.44 0.39];
    set(gca, 'Position', pos)
pcolorm(lat,lon,squeeze(orec(:,:,2,1,2)))
clim([0 3])
geoshow(counties,'facecolor','none')
colormap(ax4,'sky')
geoshow(counties,'facecolor','none')
text(-0.1, -0.035, '(d)', 'Units', 'Normalized', 'VerticalAlignment',...
        'Top', 'HorizontalAlignment', 'Left', 'FontSize', 12, 'FontWeight', 'bold');
title('Suitability by Grape Type')
saveas(gcf,'GrapesPaper10.png')
close all

% 2071-2100

h = figure; 
sgtitle('CMIP6 Estimated 80th Percentile Fraction of LTIE Years (ssp 370, 2071-2100)')
h.Position = [657 174 1020 749];
subplot(221), ax1 = usamap([36.6 41.4],[-109.4 -101.6]);
pos = [0.05	0.51 0.44 0.39];
    set(gca, 'Position', pos)
pcolorm(lat,lon,squeeze(mkav(:,:,2,2,2)))
colorbar
clim([0 1])
geoshow(counties,'facecolor','none')
colormap(flipud(viridis_cmap))
geoshow(counties,'facecolor','none')
text(-0.1, -0.035, '(a)', 'Units', 'Normalized', 'VerticalAlignment',...
        'Top', 'HorizontalAlignment', 'Left', 'FontSize', 12, 'FontWeight', 'bold');
title('European Varieties')

subplot(222), ax2 = usamap([36.6 41.4],[-109.4 -101.6]);
pos = [0.55	0.51 0.44 0.39];
    set(gca, 'Position', pos)
pcolorm(lat,lon,squeeze(hmkav(:,:,2,2,2)))
colorbar
clim([0 1])
geoshow(counties,'facecolor','none')
colormap(flipud(viridis_cmap))
geoshow(counties,'facecolor','none')
text(-0.1, -0.035, '(b)', 'Units', 'Normalized', 'VerticalAlignment',...
        'Top', 'HorizontalAlignment', 'Left', 'FontSize', 12, 'FontWeight', 'bold');
title('Mixed Cultivars')

subplot(223), ax3 = usamap([36.6 41.4],[-109.4 -101.6]);
pos = [0.05	0.05 0.44 0.39];
    set(gca, 'Position', pos)
pcolorm(lat,lon,squeeze(cmkav(:,:,2,2,2)))
colorbar
clim([0 1])
geoshow(counties,'facecolor','none')
colormap(flipud(viridis_cmap))
geoshow(counties,'facecolor','none')
text(-0.1, -0.035, '(c)', 'Units', 'Normalized', 'VerticalAlignment',...
        'Top', 'HorizontalAlignment', 'Left', 'FontSize', 12, 'FontWeight', 'bold');
title('Hardy Mixed Cultivars')

subplot(224), ax4 = usamap([36.6 41.4],[-109.4 -101.6]);
pos = [0.55 0.05 0.44 0.39];
    set(gca, 'Position', pos)
pcolorm(lat,lon,squeeze(orec(:,:,2,2,2)))
clim([0 3])
geoshow(counties,'facecolor','none')
colormap(ax4,'sky')
geoshow(counties,'facecolor','none')
text(-0.1, -0.035, '(d)', 'Units', 'Normalized', 'VerticalAlignment',...
        'Top', 'HorizontalAlignment', 'Left', 'FontSize', 12, 'FontWeight', 'bold');
title('Suitability by Grape Type')
saveas(gcf,'GrapesPaper11.png')
close all

%ssp585 
% 2035-2064

h = figure; 
sgtitle('CMIP6 Estimated 80th Percentile Fraction of LTIE Years (ssp 585, 2035-2064)')
h.Position = [657 174 1020 749];
subplot(221), ax1 = usamap([36.6 41.4],[-109.4 -101.6]);
pos = [0.05	0.51 0.44 0.39];
    set(gca, 'Position', pos)
pcolorm(lat,lon,squeeze(mkav(:,:,3,1,2)))
colorbar
clim([0 1])
geoshow(counties,'facecolor','none')
colormap(flipud(viridis_cmap))
geoshow(counties,'facecolor','none')
text(-0.1, -0.035, '(a)', 'Units', 'Normalized', 'VerticalAlignment',...
        'Top', 'HorizontalAlignment', 'Left', 'FontSize', 12, 'FontWeight', 'bold');
title('European Varieties')

subplot(222), ax2 = usamap([36.6 41.4],[-109.4 -101.6]);
pos = [0.55	0.51 0.44 0.39];
    set(gca, 'Position', pos)
pcolorm(lat,lon,squeeze(hmkav(:,:,3,1,2)))
colorbar
clim([0 1])
geoshow(counties,'facecolor','none')
colormap(flipud(viridis_cmap))
geoshow(counties,'facecolor','none')
text(-0.1, -0.035, '(b)', 'Units', 'Normalized', 'VerticalAlignment',...
        'Top', 'HorizontalAlignment', 'Left', 'FontSize', 12, 'FontWeight', 'bold');
title('Mixed Cultivars')

subplot(223), ax3 = usamap([36.6 41.4],[-109.4 -101.6]);
pos = [0.05	0.05 0.44 0.39];
    set(gca, 'Position', pos)
pcolorm(lat,lon,squeeze(cmkav(:,:,3,1,2)))
colorbar
clim([0 1])
geoshow(counties,'facecolor','none')
colormap(flipud(viridis_cmap))
geoshow(counties,'facecolor','none')
text(-0.1, -0.035, '(c)', 'Units', 'Normalized', 'VerticalAlignment',...
        'Top', 'HorizontalAlignment', 'Left', 'FontSize', 12, 'FontWeight', 'bold');
title('Hardy Mixed Cultivars')

subplot(224), ax4 = usamap([36.6 41.4],[-109.4 -101.6]);
pos = [0.55 0.05 0.44 0.39];
    set(gca, 'Position', pos)
pcolorm(lat,lon,squeeze(orec(:,:,3,1,2)))
clim([0 3])
geoshow(counties,'facecolor','none')
colormap(ax4,'sky')
geoshow(counties,'facecolor','none')
text(-0.1, -0.035, '(d)', 'Units', 'Normalized', 'VerticalAlignment',...
        'Top', 'HorizontalAlignment', 'Left', 'FontSize', 12, 'FontWeight', 'bold');
title('Suitability by Grape Type')
saveas(gcf,'GrapesPaper12.png')
close all

% 2071-2100

h = figure; 
sgtitle('CMIP6 Estimated 80th Percentile Fraction of LTIE Years (ssp 585, 2071-2100)')
h.Position = [657 174 1020 749];
subplot(221), ax1 = usamap([36.6 41.4],[-109.4 -101.6]);
pos = [0.05	0.51 0.44 0.39];
    set(gca, 'Position', pos)
pcolorm(lat,lon,squeeze(mkav(:,:,3,2,2)))
colorbar
clim([0 1])
geoshow(counties,'facecolor','none')
colormap(flipud(viridis_cmap))
geoshow(counties,'facecolor','none')
text(-0.1, -0.035, '(a)', 'Units', 'Normalized', 'VerticalAlignment',...
        'Top', 'HorizontalAlignment', 'Left', 'FontSize', 12, 'FontWeight', 'bold');
title('European Varieties')

subplot(222), ax2 = usamap([36.6 41.4],[-109.4 -101.6]);
pos = [0.55	0.51 0.44 0.39];
    set(gca, 'Position', pos)
pcolorm(lat,lon,squeeze(hmkav(:,:,3,2,2)))
colorbar
clim([0 1])
geoshow(counties,'facecolor','none')
colormap(flipud(viridis_cmap))
geoshow(counties,'facecolor','none')
text(-0.1, -0.035, '(b)', 'Units', 'Normalized', 'VerticalAlignment',...
        'Top', 'HorizontalAlignment', 'Left', 'FontSize', 12, 'FontWeight', 'bold');
title('Mixed Cultivars')

subplot(223), ax3 = usamap([36.6 41.4],[-109.4 -101.6]);
pos = [0.05	0.05 0.44 0.39];
    set(gca, 'Position', pos)
pcolorm(lat,lon,squeeze(cmkav(:,:,3,2,2)))
colorbar
clim([0 1])
geoshow(counties,'facecolor','none')
colormap(flipud(viridis_cmap))
geoshow(counties,'facecolor','none')
text(-0.1, -0.035, '(c)', 'Units', 'Normalized', 'VerticalAlignment',...
        'Top', 'HorizontalAlignment', 'Left', 'FontSize', 12, 'FontWeight', 'bold');
title('Hardy Mixed Cultivars')

subplot(224), ax4 = usamap([36.6 41.4],[-109.4 -101.6]);
pos = [0.55 0.05 0.44 0.39];
    set(gca, 'Position', pos)
pcolorm(lat,lon,squeeze(orec(:,:,3,2,2)))
clim([0 3])
geoshow(counties,'facecolor','none')
colormap(ax4,'sky')
geoshow(counties,'facecolor','none')
text(-0.1, -0.035, '(d)', 'Units', 'Normalized', 'VerticalAlignment',...
        'Top', 'HorizontalAlignment', 'Left', 'FontSize', 12, 'FontWeight', 'bold');
title('Suitability by Grape Type')
saveas(gcf,'GrapesPaper13.png')
close all

%% 20th percentile

%ssp 245 
% 2035-2064

h = figure; 
sgtitle('CMIP6 Estimated 20th Percentile Fraction of LTIE Years (ssp 245, 2035-2064)')
h.Position = [657 174 1020 749];
subplot(221), ax1 = usamap([36.6 41.4],[-109.4 -101.6]);
pos = [0.05	0.51 0.44 0.39];
    set(gca, 'Position', pos)
pcolorm(lat,lon,squeeze(mkav(:,:,1,1,3)))
colorbar
clim([0 1])
geoshow(counties,'facecolor','none')
colormap(flipud(viridis_cmap))
geoshow(counties,'facecolor','none')
text(-0.1, -0.035, '(a)', 'Units', 'Normalized', 'VerticalAlignment',...
        'Top', 'HorizontalAlignment', 'Left', 'FontSize', 12, 'FontWeight', 'bold');
title('European Varieties')

subplot(222), ax2 = usamap([36.6 41.4],[-109.4 -101.6]);
pos = [0.55	0.51 0.44 0.39];
    set(gca, 'Position', pos)
pcolorm(lat,lon,squeeze(hmkav(:,:,1,1,3)))
colorbar
clim([0 1])
geoshow(counties,'facecolor','none')
colormap(flipud(viridis_cmap))
geoshow(counties,'facecolor','none')
text(-0.1, -0.035, '(b)', 'Units', 'Normalized', 'VerticalAlignment',...
        'Top', 'HorizontalAlignment', 'Left', 'FontSize', 12, 'FontWeight', 'bold');
title('Mixed Cultivars')

subplot(223), ax3 = usamap([36.6 41.4],[-109.4 -101.6]);
pos = [0.05	0.05 0.44 0.39];
    set(gca, 'Position', pos)
pcolorm(lat,lon,squeeze(cmkav(:,:,1,1,3)))
colorbar
clim([0 1])
geoshow(counties,'facecolor','none')
colormap(flipud(viridis_cmap))
geoshow(counties,'facecolor','none')
text(-0.1, -0.035, '(c)', 'Units', 'Normalized', 'VerticalAlignment',...
        'Top', 'HorizontalAlignment', 'Left', 'FontSize', 12, 'FontWeight', 'bold');
title('Hardy Mixed Cultivars')

subplot(224), ax4 = usamap([36.6 41.4],[-109.4 -101.6]);
pos = [0.55 0.05 0.44 0.39];
    set(gca, 'Position', pos)
pcolorm(lat,lon,squeeze(orec(:,:,1,1,3)))
clim([0 3])
geoshow(counties,'facecolor','none')
colormap(ax4,'sky')
geoshow(counties,'facecolor','none')
text(-0.1, -0.035, '(d)', 'Units', 'Normalized', 'VerticalAlignment',...
        'Top', 'HorizontalAlignment', 'Left', 'FontSize', 12, 'FontWeight', 'bold');
title('Suitability by Grape Type')
saveas(gcf,'GrapesPaper14.png')
close all

% 2071-2100

h = figure; 
sgtitle('CMIP6 Estimated 20th Percentile Fraction of LTIE Years (ssp 245, 2071-2100)')
h.Position = [657 174 1020 749];
subplot(221), ax1 = usamap([36.6 41.4],[-109.4 -101.6]);
pos = [0.05	0.51 0.44 0.39];
    set(gca, 'Position', pos)
pcolorm(lat,lon,squeeze(mkav(:,:,1,2,3)))
colorbar
clim([0 1])
geoshow(counties,'facecolor','none')
colormap(flipud(viridis_cmap))
geoshow(counties,'facecolor','none')
text(-0.1, -0.035, '(a)', 'Units', 'Normalized', 'VerticalAlignment',...
        'Top', 'HorizontalAlignment', 'Left', 'FontSize', 12, 'FontWeight', 'bold');
title('European Varieties')

subplot(222), ax2 = usamap([36.6 41.4],[-109.4 -101.6]);
pos = [0.55	0.51 0.44 0.39];
    set(gca, 'Position', pos)
pcolorm(lat,lon,squeeze(hmkav(:,:,1,2,3)))
colorbar
clim([0 1])
geoshow(counties,'facecolor','none')
colormap(flipud(viridis_cmap))
geoshow(counties,'facecolor','none')
text(-0.1, -0.035, '(b)', 'Units', 'Normalized', 'VerticalAlignment',...
        'Top', 'HorizontalAlignment', 'Left', 'FontSize', 12, 'FontWeight', 'bold');
title('Mixed Cultivars')

subplot(223), ax3 = usamap([36.6 41.4],[-109.4 -101.6]);
pos = [0.05	0.05 0.44 0.39];
    set(gca, 'Position', pos)
pcolorm(lat,lon,squeeze(cmkav(:,:,1,2,3)))
colorbar
clim([0 1])
geoshow(counties,'facecolor','none')
colormap(flipud(viridis_cmap))
geoshow(counties,'facecolor','none')
text(-0.1, -0.035, '(c)', 'Units', 'Normalized', 'VerticalAlignment',...
        'Top', 'HorizontalAlignment', 'Left', 'FontSize', 12, 'FontWeight', 'bold');
title('Hardy Mixed Cultivars')

subplot(224), ax4 = usamap([36.6 41.4],[-109.4 -101.6]);
pos = [0.55 0.05 0.44 0.39];
    set(gca, 'Position', pos)
pcolorm(lat,lon,squeeze(orec(:,:,1,2,3)))
clim([0 3])
geoshow(counties,'facecolor','none')
colormap(ax4,'sky')
geoshow(counties,'facecolor','none')
text(-0.1, -0.035, '(d)', 'Units', 'Normalized', 'VerticalAlignment',...
        'Top', 'HorizontalAlignment', 'Left', 'FontSize', 12, 'FontWeight', 'bold');
title('Suitability by Grape Type')
saveas(gcf,'GrapesPaper15.png')
close all

%ssp370 
% 2035-2064

h = figure; 
sgtitle('CMIP6 Estimated 20th Percentile Fraction of LTIE Years (ssp 370, 2035-2064)')
h.Position = [657 174 1020 749];
subplot(221), ax1 = usamap([36.6 41.4],[-109.4 -101.6]);
pos = [0.05	0.51 0.44 0.39];
    set(gca, 'Position', pos)
pcolorm(lat,lon,squeeze(mkav(:,:,2,1,3)))
colorbar
clim([0 1])
geoshow(counties,'facecolor','none')
colormap(flipud(viridis_cmap))
geoshow(counties,'facecolor','none')
text(-0.1, -0.035, '(a)', 'Units', 'Normalized', 'VerticalAlignment',...
        'Top', 'HorizontalAlignment', 'Left', 'FontSize', 12, 'FontWeight', 'bold');
title('European Varieties')

subplot(222), ax2 = usamap([36.6 41.4],[-109.4 -101.6]);
pos = [0.55	0.51 0.44 0.39];
    set(gca, 'Position', pos)
pcolorm(lat,lon,squeeze(hmkav(:,:,2,1,3)))
colorbar
clim([0 1])
geoshow(counties,'facecolor','none')
colormap(flipud(viridis_cmap))
geoshow(counties,'facecolor','none')
text(-0.1, -0.035, '(b)', 'Units', 'Normalized', 'VerticalAlignment',...
        'Top', 'HorizontalAlignment', 'Left', 'FontSize', 12, 'FontWeight', 'bold');
title('Mixed Cultivars')

subplot(223), ax3 = usamap([36.6 41.4],[-109.4 -101.6]);
pos = [0.05	0.05 0.44 0.39];
    set(gca, 'Position', pos)
pcolorm(lat,lon,squeeze(cmkav(:,:,2,1,3)))
colorbar
clim([0 1])
geoshow(counties,'facecolor','none')
colormap(flipud(viridis_cmap))
geoshow(counties,'facecolor','none')
text(-0.1, -0.035, '(c)', 'Units', 'Normalized', 'VerticalAlignment',...
        'Top', 'HorizontalAlignment', 'Left', 'FontSize', 12, 'FontWeight', 'bold');
title('Hardy Mixed Cultivars')

subplot(224), ax4 = usamap([36.6 41.4],[-109.4 -101.6]);
pos = [0.55 0.05 0.44 0.39];
    set(gca, 'Position', pos)
pcolorm(lat,lon,squeeze(orec(:,:,2,1,3)))
clim([0 3])
geoshow(counties,'facecolor','none')
colormap(ax4,'sky')
geoshow(counties,'facecolor','none')
text(-0.1, -0.035, '(d)', 'Units', 'Normalized', 'VerticalAlignment',...
        'Top', 'HorizontalAlignment', 'Left', 'FontSize', 12, 'FontWeight', 'bold');
title('Suitability by Grape Type')
saveas(gcf,'GrapesPaper16.png')
close all

% 2071-2100

h = figure; 
sgtitle('CMIP6 Estimated 20th Percentile Fraction of LTIE Years (ssp 370, 2071-2100)')
h.Position = [657 174 1020 749];
subplot(221), ax1 = usamap([36.6 41.4],[-109.4 -101.6]);
pos = [0.05	0.51 0.44 0.39];
    set(gca, 'Position', pos)
pcolorm(lat,lon,squeeze(mkav(:,:,2,2,3)))
colorbar
clim([0 1])
geoshow(counties,'facecolor','none')
colormap(flipud(viridis_cmap))
geoshow(counties,'facecolor','none')
text(-0.1, -0.035, '(a)', 'Units', 'Normalized', 'VerticalAlignment',...
        'Top', 'HorizontalAlignment', 'Left', 'FontSize', 12, 'FontWeight', 'bold');
title('European Varieties')

subplot(222), ax2 = usamap([36.6 41.4],[-109.4 -101.6]);
pos = [0.55	0.51 0.44 0.39];
    set(gca, 'Position', pos)
pcolorm(lat,lon,squeeze(hmkav(:,:,2,2,3)))
colorbar
clim([0 1])
geoshow(counties,'facecolor','none')
colormap(flipud(viridis_cmap))
geoshow(counties,'facecolor','none')
text(-0.1, -0.035, '(b)', 'Units', 'Normalized', 'VerticalAlignment',...
        'Top', 'HorizontalAlignment', 'Left', 'FontSize', 12, 'FontWeight', 'bold');
title('Mixed Cultivars')

subplot(223), ax3 = usamap([36.6 41.4],[-109.4 -101.6]);
pos = [0.05	0.05 0.44 0.39];
    set(gca, 'Position', pos)
pcolorm(lat,lon,squeeze(cmkav(:,:,2,2,3)))
colorbar
clim([0 1])
geoshow(counties,'facecolor','none')
colormap(flipud(viridis_cmap))
geoshow(counties,'facecolor','none')
text(-0.1, -0.035, '(c)', 'Units', 'Normalized', 'VerticalAlignment',...
        'Top', 'HorizontalAlignment', 'Left', 'FontSize', 12, 'FontWeight', 'bold');
title('Hardy Mixed Cultivars')

subplot(224), ax4 = usamap([36.6 41.4],[-109.4 -101.6]);
pos = [0.55 0.05 0.44 0.39];
    set(gca, 'Position', pos)
pcolorm(lat,lon,squeeze(orec(:,:,2,2,3)))
clim([0 3])
geoshow(counties,'facecolor','none')
colormap(ax4,'sky')
geoshow(counties,'facecolor','none')
text(-0.1, -0.035, '(d)', 'Units', 'Normalized', 'VerticalAlignment',...
        'Top', 'HorizontalAlignment', 'Left', 'FontSize', 12, 'FontWeight', 'bold');
title('Suitability by Grape Type')
saveas(gcf,'GrapesPaper17.png')
close all

%ssp585 
% 2035-2064

h = figure; 
sgtitle('CMIP6 Estimated 20th Percentile Fraction of LTIE Years (ssp 585, 2035-2064)')
h.Position = [657 174 1020 749];
subplot(221), ax1 = usamap([36.6 41.4],[-109.4 -101.6]);
pos = [0.05	0.51 0.44 0.39];
    set(gca, 'Position', pos)
pcolorm(lat,lon,squeeze(mkav(:,:,3,1,3)))
colorbar
clim([0 1])
geoshow(counties,'facecolor','none')
colormap(flipud(viridis_cmap))
geoshow(counties,'facecolor','none')
text(-0.1, -0.035, '(a)', 'Units', 'Normalized', 'VerticalAlignment',...
        'Top', 'HorizontalAlignment', 'Left', 'FontSize', 12, 'FontWeight', 'bold');
title('European Varieties')

subplot(222), ax2 = usamap([36.6 41.4],[-109.4 -101.6]);
pos = [0.55	0.51 0.44 0.39];
    set(gca, 'Position', pos)
pcolorm(lat,lon,squeeze(hmkav(:,:,3,1,3)))
colorbar
clim([0 1])
geoshow(counties,'facecolor','none')
colormap(flipud(viridis_cmap))
geoshow(counties,'facecolor','none')
text(-0.1, -0.035, '(b)', 'Units', 'Normalized', 'VerticalAlignment',...
        'Top', 'HorizontalAlignment', 'Left', 'FontSize', 12, 'FontWeight', 'bold');
title('Mixed Cultivars')

subplot(223), ax3 = usamap([36.6 41.4],[-109.4 -101.6]);
pos = [0.05	0.05 0.44 0.39];
    set(gca, 'Position', pos)
pcolorm(lat,lon,squeeze(cmkav(:,:,3,1,3)))
colorbar
clim([0 1])
geoshow(counties,'facecolor','none')
colormap(flipud(viridis_cmap))
geoshow(counties,'facecolor','none')
text(-0.1, -0.035, '(c)', 'Units', 'Normalized', 'VerticalAlignment',...
        'Top', 'HorizontalAlignment', 'Left', 'FontSize', 12, 'FontWeight', 'bold');
title('Hardy Mixed Cultivars')

subplot(224), ax4 = usamap([36.6 41.4],[-109.4 -101.6]);
pos = [0.55 0.05 0.44 0.39];
    set(gca, 'Position', pos)
pcolorm(lat,lon,squeeze(orec(:,:,3,1,3)))
clim([0 3])
geoshow(counties,'facecolor','none')
colormap(ax4,'sky')
geoshow(counties,'facecolor','none')
text(-0.1, -0.035, '(d)', 'Units', 'Normalized', 'VerticalAlignment',...
        'Top', 'HorizontalAlignment', 'Left', 'FontSize', 12, 'FontWeight', 'bold');
title('Suitability by Grape Type')
saveas(gcf,'GrapesPaper18.png')
close all

% 2071-2100

h = figure; 
sgtitle('CMIP6 Estimated 20th Percentile Fraction of LTIE Years (ssp 585, 2071-2100)')
h.Position = [657 174 1020 749];
subplot(221), ax1 = usamap([36.6 41.4],[-109.4 -101.6]);
pos = [0.05	0.51 0.44 0.39];
    set(gca, 'Position', pos)
pcolorm(lat,lon,squeeze(mkav(:,:,3,2,3)))
colorbar
clim([0 1])
geoshow(counties,'facecolor','none')
colormap(flipud(viridis_cmap))
geoshow(counties,'facecolor','none')
text(-0.1, -0.035, '(a)', 'Units', 'Normalized', 'VerticalAlignment',...
        'Top', 'HorizontalAlignment', 'Left', 'FontSize', 12, 'FontWeight', 'bold');
title('European Varieties')

subplot(222), ax2 = usamap([36.6 41.4],[-109.4 -101.6]);
pos = [0.55	0.51 0.44 0.39];
    set(gca, 'Position', pos)
pcolorm(lat,lon,squeeze(hmkav(:,:,3,2,3)))
colorbar
clim([0 1])
geoshow(counties,'facecolor','none')
colormap(flipud(viridis_cmap))
geoshow(counties,'facecolor','none')
text(-0.1, -0.035, '(b)', 'Units', 'Normalized', 'VerticalAlignment',...
        'Top', 'HorizontalAlignment', 'Left', 'FontSize', 12, 'FontWeight', 'bold');
title('Mixed Cultivars')

subplot(223), ax3 = usamap([36.6 41.4],[-109.4 -101.6]);
pos = [0.05	0.05 0.44 0.39];
    set(gca, 'Position', pos)
pcolorm(lat,lon,squeeze(cmkav(:,:,3,2,3)))
colorbar
clim([0 1])
geoshow(counties,'facecolor','none')
colormap(flipud(viridis_cmap))
geoshow(counties,'facecolor','none')
text(-0.1, -0.035, '(c)', 'Units', 'Normalized', 'VerticalAlignment',...
        'Top', 'HorizontalAlignment', 'Left', 'FontSize', 12, 'FontWeight', 'bold');
title('Hardy Mixed Cultivars')

subplot(224), ax4 = usamap([36.6 41.4],[-109.4 -101.6]);
pos = [0.55 0.05 0.44 0.39];
    set(gca, 'Position', pos)
pcolorm(lat,lon,squeeze(orec(:,:,3,2,3)))
clim([0 3])
geoshow(counties,'facecolor','none')
colormap(ax4,'sky')
geoshow(counties,'facecolor','none')
text(-0.1, -0.035, '(d)', 'Units', 'Normalized', 'VerticalAlignment',...
        'Top', 'HorizontalAlignment', 'Left', 'FontSize', 12, 'FontWeight', 'bold');
title('Suitability by Grape Type')
saveas(gcf,'GrapesPaper19.png')
close all

%%
%compare this to PRISM

yrs = ['1984';'1985';'1986';'1987';'1988';'1989';...
    '1990';'1991';'1992';'1993';'1994';'1995';'1996';'1997';'1998';'1999';...
    '2000';'2001';'2002';'2003';'2004';'2005';'2006';'2007';'2008';'2009';...
    '2010';'2011';'2012';'2013';'2014'];

mos = ['01';'02';'03';'04';'05';'06';'07';'08';'09';'10';'11';'12'];
dys = ['01';'02';'03';'04';'05';'06';'07';'08';'09';'10';'11';'12';...
    '13';'14';'15';'16';'17';'18';'19';'20';'21';'22';'23';'24';'25';'26';...
    '27';'28';'29';'30';'31'];

K = [31 30 31 31 28 31 30 31 30 31 31 30];

lats = linspace(24.0625,49.9375,621);
lons = linspace(-125.0208,-66.4792,1405);
lats = lats(310:407);
lons = lons(385:554);

kpr = zeros(98,170);
kpry = zeros(98,170,30);

for i = 1:30
    jd = 1;
    for j = 1:12
        for k = 1:K(k)

            if j < 4
                filename = sprintf('H:/PRISM Data/Minimum Temperature/%s/PRISM_tmin_stable_4kmD2_%s%s%s_bil.bil',yrs(i,:),yrs(i,:),mos(j+9,:),dys(k,:));
            else
                filename = sprintf('H:/PRISM Data/Minimum Temperature/%s/PRISM_tmin_stable_4kmD2_%s%s%s_bil.bil',yrs(i+1,:),yrs(i+1,:),mos(j-3,:),dys(k,:));
            end

            a = multibandread(filename,[621 1405 1],'float32',0,'bil','ieee-le');
            a = permute(a,[2,1]);
            for c = 1:1405
                a(:,c) = flip(a(:,c));
            end
            a = a(310:407,385:554);
            a = a.*9./5+32;

            for x = 1:98
                for y = 1:170
                    if kpry(x,y,i) == 0
                        if (a(x,y) < -7.5) || (jd < 32 && a(x,y) < 10) ||...
                                (a(x,y) < 5 && jd < 47) || (a(x,y) < 0 && jd < 62) ||...
                                (a(x,y) < 28 && jd > 227)
                            kpry(x,y,i) = 1;
                        end
                    end
                end
            end
            jd = jd + 1;
        end
    end
    disp(i)
end

for x = 1:98
    for y = 1:170
        kpr(x,y) = sum(kpry(x,y,:))/30;
    end
end

figure; ax = usamap([36.6 41.4],[-109.4 -101.6]);
pcolorm(lat,lon,kpr)
colorbar
clim([0 1])
geoshow(counties,'facecolor','none')
colormap(flipud(viridis_cmap))
geoshow(counties,'facecolor','none')
title({'PRISM Estimated Fraction of LTIe Years';...
    '1985-2014'})
            

%% LTIE Frequency as a function of time horizon and ssp

figure; ax = usamap([36.6 41.4],[-109.4 -101.6]);
pcolorm(lat,lon,squeeze(mkav(:,:,1,1)))
colorbar
clim([0 1])
geoshow(counties,'facecolor','none')
colormap(flipud(viridis_cmap))
geoshow(counties,'facecolor','none')
title({'CMIP6 Ensemble Fraction of LTIE Years';...
    '2035-2064 ssp245'})

figure; ax = usamap([36.6 41.4],[-109.4 -101.6]);
pcolorm(lat,lon,squeeze(mkav(:,:,2,1)))
colorbar
clim([0 1])
geoshow(counties,'facecolor','none')
colormap(flipud(viridis_cmap))
geoshow(counties,'facecolor','none')
title({'CMIP6 Ensemble Fraction of LTIE Years';...
    '2035-2064 ssp370'})

figure; ax = usamap([36.6 41.4],[-109.4 -101.6]);
pcolorm(lat,lon,squeeze(mkav(:,:,3,1)))
colorbar
clim([0 1])
geoshow(counties,'facecolor','none')
colormap(flipud(viridis_cmap))
geoshow(counties,'facecolor','none')
title({'CMIP6 Ensemble Fraction of LTIE Years';...
    '2035-2064 ssp585'})


figure; ax = usamap([36.6 41.4],[-109.4 -101.6]);
pcolorm(lat,lon,squeeze(mkav(:,:,1,2)))
colorbar
clim([0 1])
geoshow(counties,'facecolor','none')
colormap(flipud(viridis_cmap))
geoshow(counties,'facecolor','none')
title({'CMIP6 Ensemble Fraction of LTIE Years';...
    '2071-2100 ssp245'})

figure; ax = usamap([36.6 41.4],[-109.4 -101.6]);
pcolorm(lat,lon,squeeze(mkav(:,:,2,2)))
colorbar
clim([0 1])
geoshow(counties,'facecolor','none')
colormap(flipud(viridis_cmap))
geoshow(counties,'facecolor','none')
title({'CMIP6 Ensemble Fraction of LTIE Years';...
    '2071-2100 ssp370'})

figure; ax = usamap([36.6 41.4],[-109.4 -101.6]);
pcolorm(lat,lon,squeeze(mkav(:,:,3,2)))
colorbar
clim([0 1])
geoshow(counties,'facecolor','none')
colormap(flipud(viridis_cmap))
geoshow(counties,'facecolor','none')
title({'CMIP6 Ensemble Fraction of LTIE Years';...
    '2071-2100 ssp585'})

%% Differences from present conditions


figure; ax = usamap([36.6 41.4],[-109.4 -101.6]);
pcolorm(lat,lon,mkavN - squeeze(mkav(:,:,1,1)))
colorbar
clim([-1 1])
geoshow(counties,'facecolor','none')
colormap(corrcmap)
geoshow(counties,'facecolor','none')
title({'Decrease in Fraction of LTIE Years:';...
    'CMIP6 Ensemble 1985-2014 - 2035-2064 ssp245'})

figure; ax = usamap([36.6 41.4],[-109.4 -101.6]);
pcolorm(lat,lon,mkavN - squeeze(mkav(:,:,2,1)))
colorbar
clim([-1 1])
geoshow(counties,'facecolor','none')
colormap(corrcmap)
geoshow(counties,'facecolor','none')
title({'Decrease in Fraction of LTIE Years:';...
    'CMIP6 Ensemble 1985-2014 - 2035-2064 ssp370'})

figure; ax = usamap([36.6 41.4],[-109.4 -101.6]);
pcolorm(lat,lon,mkavN - squeeze(mkav(:,:,3,1)))
colorbar
clim([-1 1])
geoshow(counties,'facecolor','none')
colormap(corrcmap)
geoshow(counties,'facecolor','none')
title({'Decrease in Fraction of LTIE Years:';...
    'CMIP6 Ensemble 1985-2014 - 2035-2064 ssp585'})


figure; ax = usamap([36.6 41.4],[-109.4 -101.6]);
pcolorm(lat,lon,mkavN - squeeze(mkav(:,:,1,2)))
colorbar
clim([-1 1])
geoshow(counties,'facecolor','none')
colormap(corrcmap)
geoshow(counties,'facecolor','none')
title({'Decrease in Fraction of LTIE Years:';...
    'CMIP6 Ensemble 1985-2014 - 2071-2100 ssp245'})

figure; ax = usamap([36.6 41.4],[-109.4 -101.6]);
pcolorm(lat,lon,mkavN - squeeze(mkav(:,:,2,2)))
colorbar
clim([-1 1])
geoshow(counties,'facecolor','none')
colormap(corrcmap)
geoshow(counties,'facecolor','none')
title({'Decrease in Fraction of LTIE Years:';...
    'CMIP6 Ensemble 1985-2014 - 2071-2100 ssp370'})

figure; ax = usamap([36.6 41.4],[-109.4 -101.6]);
pcolorm(lat,lon,mkavN - squeeze(mkav(:,:,3,2)))
colorbar
clim([-1 1])
geoshow(counties,'facecolor','none')
colormap(corrcmap)
geoshow(counties,'facecolor','none')
title({'Decrease in Fraction of LTIE Years:';...
    'CMIP6 Ensemble 1985-2014 - 2071-2100 ssp585'})

%% Model Inner Quartile Difference

figure; ax = usamap([36.6 41.4],[-109.4 -101.6]);
pcolorm(lat,lon,squeeze(iqr(:,:,1,1)))
colorbar
geoshow(counties,'facecolor','none')
colormap(corrcmap(1001:2001,:))
clim([0 0.5])
geoshow(counties,'facecolor','none')
title({'75th Percentile - 25th Percentile Fraction of LTIE Years';...
    'CMIP6 Ensemble 2035-2064 ssp245'})

figure; ax = usamap([36.6 41.4],[-109.4 -101.6]);
pcolorm(lat,lon,squeeze(iqr(:,:,2,1)))
colorbar
geoshow(counties,'facecolor','none')
colormap(corrcmap(1001:2001,:))
clim([0 0.5])
geoshow(counties,'facecolor','none')
title({'75th Percentile - 25th Percentile Fraction of LTIE Years';...
    'CMIP6 Ensemble 2035-2064 ssp370'})

figure; ax = usamap([36.6 41.4],[-109.4 -101.6]);
pcolorm(lat,lon,squeeze(iqr(:,:,3,1)))
colorbar
geoshow(counties,'facecolor','none')
colormap(corrcmap(1001:2001,:))
clim([0 0.5])
geoshow(counties,'facecolor','none')
title({'75th Percentile - 25th Percentile Fraction of LTIE Years';...
    'CMIP6 Ensemble 2035-2064 ssp585'})

figure; ax = usamap([36.6 41.4],[-109.4 -101.6]);
pcolorm(lat,lon,squeeze(iqr(:,:,1,2)))
colorbar
geoshow(counties,'facecolor','none')
colormap(corrcmap(1001:2001,:))
clim([0 0.5])
geoshow(counties,'facecolor','none')
title({'75th Percentile - 25th Percentile Fraction of LTIE Years';...
    'CMIP6 Ensemble 2071-2100 ssp245'})

figure; ax = usamap([36.6 41.4],[-109.4 -101.6]);
pcolorm(lat,lon,squeeze(iqr(:,:,2,2)))
colorbar
geoshow(counties,'facecolor','none')
colormap(corrcmap(1001:2001,:))
clim([0 0.5])
geoshow(counties,'facecolor','none')
title({'75th Percentile - 25th Percentile Fraction of LTIE Years';...
    'CMIP6 Ensemble 2071-2100 ssp370'})

figure; ax = usamap([36.6 41.4],[-109.4 -101.6]);
pcolorm(lat,lon,squeeze(iqr(:,:,3,2)))
colorbar
geoshow(counties,'facecolor','none')
colormap(corrcmap(1001:2001,:))
clim([0 0.5])
geoshow(counties,'facecolor','none')
title({'75th Percentile - 25th Percentile Fraction of LTIE Years';...
    'CMIP6 Ensemble 2071-2100 ssp585'})


%% "Recommended" Based on 80% of models showing 20% or fewer LTIE years

figure; ax = usamap([36.6 41.4],[-109.4 -101.6]);
pcolorm(lat,lon,squeeze(crec(:,:,1,1)))
colorbar
geoshow(counties,'facecolor','none')
colormap("sky")
geoshow(counties,'facecolor','none')
title({'Colorado Viticultural Exploration Opportunities';...
    'CMIP6 Ensemble 2035-2064 ssp245'})

figure; ax = usamap([36.6 41.4],[-109.4 -101.6]);
pcolorm(lat,lon,squeeze(crec(:,:,2,1)))
colorbar
geoshow(counties,'facecolor','none')
colormap("sky")
geoshow(counties,'facecolor','none')
title({'Colorado Viticultural Exploration Opportunities';...
    'CMIP6 Ensemble 2035-2064 ssp370'})

figure; ax = usamap([36.6 41.4],[-109.4 -101.6]);
pcolorm(lat,lon,squeeze(crec(:,:,3,1)))
colorbar
geoshow(counties,'facecolor','none')
colormap("sky")
geoshow(counties,'facecolor','none')
title({'Colorado Viticultural Exploration Opportunities';...
    'CMIP6 Ensemble 2035-2064 ssp585'})

figure; ax = usamap([36.6 41.4],[-109.4 -101.6]);
pcolorm(lat,lon,squeeze(crec(:,:,1,2)))
colorbar
geoshow(counties,'facecolor','none')
colormap("sky")
geoshow(counties,'facecolor','none')
title({'Colorado Viticultural Exploration Opportunities';...
    'CMIP6 Ensemble 2071-2100 ssp245'})

figure; ax = usamap([36.6 41.4],[-109.4 -101.6]);
pcolorm(lat,lon,squeeze(crec(:,:,2,2)))
colorbar
geoshow(counties,'facecolor','none')
colormap("sky")
geoshow(counties,'facecolor','none')
title({'Colorado Viticultural Exploration Opportunities';...
    'CMIP6 Ensemble 2071-2100 ssp370'})

figure; ax = usamap([36.6 41.4],[-109.4 -101.6]);
pcolorm(lat,lon,squeeze(crec(:,:,3,2)))
colorbar
geoshow(counties,'facecolor','none')
colormap("sky")
geoshow(counties,'facecolor','none')
title({'Colorado Viticultural Exploration Opportunities';...
    'CMIP6 Ensemble 2071-2100 ssp585'})

%% how does the probability of a killing freeze change for hybrids and
%european varieties for different cities around Colordao? 

%Cities of interest: 

%Grand Junction
%Delta
%Paonia
%Montrose

%Cortez
%Durango
%Nucla
%Rangely

%Canon City
%Pueblo
%Lamar
%Boulder

city_coords = [34 10
    29 16
    31 21
    25 20
    6 7
    6 19
    22 9
    51 3
    25 62
    22 72
    19 103
    49 63]; %gridspaces for each city
cities = zeros(12,70,3,2); %city x year [2031-2100] x ssp x mixed? [y/n]

% for i = 1:12
%     for k = 1:3
%         if k == 1
%             for j = 1:70
%                 cities(i,j,k,1) = mean(k245(city_coords(i,1),city_coords(i,2),j+72:j+81));
%                 cities(i,j,k,2) = mean(hk245(city_coords(i,1),city_coords(i,2),j+72:j+81));
%             end
%         elseif k == 2
%             for j = 1:70
%                 cities(i,j,k,1) = mean(k370(city_coords(i,1),city_coords(i,2),j+72:j+81));
%                 cities(i,j,k,2) = mean(hk370(city_coords(i,1),city_coords(i,2),j+72:j+81));
%             end
%         elseif k == 3
%             for j = 1:70
%                 cities(i,j,k,1) = mean(k585(city_coords(i,1),city_coords(i,2),j+72:j+81));
%                 cities(i,j,k,2) = mean(hk585(city_coords(i,1),city_coords(i,2),j+72:j+81));
%             end
%         end
%     end
% end

for i = 1:12
    for j = 1:3
        for k = 1:2
            for m = 1:70
                cities(i,m,j,k) = 10*mean(tkav(city_coords(i,1),city_coords(i,2),m+72:m+81,j,k));
            end
        end
    end
end

figure; 
subplot(3,4,1), plot(squeeze(cities(1,:,2,1)),'linewidth',2,'color',[0.5 0 0.5])
hold on
grid on
plot(squeeze(cities(1,:,2,2)),'linewidth',2,'color',[0.9 0 0.5])
axis([1 70 0 10])
set(gca,'xtick',10:10:70,'xticklabel',['2040';'2050';'2060';'2070';'2080';'2090';'2100'])
title('Grand Junction','fontsize',12)
% legend('EU','MC')
set(gca,'fontsize',12)
subplot(3,4,2), plot(squeeze(cities(2,:,2,1)),'linewidth',2,'color',[0.5 0 0.5])
hold on
grid on
plot(squeeze(cities(2,:,2,2)),'linewidth',2,'color',[0.9 0 0.5])
axis([1 70 0 10])
set(gca,'xtick',10:10:70,'xticklabel',['2040';'2050';'2060';'2070';'2080';'2090';'2100'])
title('Delta','fontsize',12)
% legend('EU','MC')
set(gca,'fontsize',12)
subplot(3,4,3), plot(squeeze(cities(3,:,2,1)),'linewidth',2,'color',[0.5 0 0.5])
hold on
grid on
plot(squeeze(cities(3,:,2,2)),'linewidth',2,'color',[0.9 0 0.5])
axis([1 70 0 10])
set(gca,'xtick',10:10:70,'xticklabel',['2040';'2050';'2060';'2070';'2080';'2090';'2100'])
title('Paonia','fontsize',12)
% legend('EU','MC')
set(gca,'fontsize',12)
subplot(3,4,4), plot(squeeze(cities(4,:,2,1)),'linewidth',2,'color',[0.5 0 0.5])
hold on
grid on
plot(squeeze(cities(4,:,2,2)),'linewidth',2,'color',[0.9 0 0.5])
axis([1 70 0 10])
set(gca,'xtick',10:10:70,'xticklabel',['2040';'2050';'2060';'2070';'2080';'2090';'2100'])
title('Montrose','fontsize',12)
% legend('EU','MC')
set(gca,'fontsize',12)
subplot(3,4,5), plot(squeeze(cities(5,:,2,1)),'linewidth',2,'color',[0.5 0 0.5])
hold on
grid on
plot(squeeze(cities(5,:,2,2)),'linewidth',2,'color',[0.9 0 0.5])
axis([1 70 0 10])
set(gca,'xtick',10:10:70,'xticklabel',['2040';'2050';'2060';'2070';'2080';'2090';'2100'])
title('Cortez','fontsize',12)
% legend('EU','MC')
set(gca,'fontsize',12)
subplot(3,4,6), plot(squeeze(cities(6,:,2,1)),'linewidth',2,'color',[0.5 0 0.5])
hold on
grid on
plot(squeeze(cities(6,:,2,2)),'linewidth',2,'color',[0.9 0 0.5])
axis([1 70 0 10])
set(gca,'xtick',10:10:70,'xticklabel',['2040';'2050';'2060';'2070';'2080';'2090';'2100'])
title('Durango','fontsize',12)
% legend('EU','MC')
set(gca,'fontsize',12)
subplot(3,4,7), plot(squeeze(cities(7,:,2,1)),'linewidth',2,'color',[0.5 0 0.5])
hold on
grid on
plot(squeeze(cities(7,:,2,2)),'linewidth',2,'color',[0.9 0 0.5])
axis([1 70 0 10])
set(gca,'xtick',10:10:70,'xticklabel',['2040';'2050';'2060';'2070';'2080';'2090';'2100'])
title('Nucla','fontsize',12)
% legend('EU','MC')
set(gca,'fontsize',12)
subplot(3,4,8), plot(squeeze(cities(8,:,2,1)),'linewidth',2,'color',[0.5 0 0.5])
hold on
grid on
plot(squeeze(cities(8,:,2,2)),'linewidth',2,'color',[0.9 0 0.5])
axis([1 70 0 10])
set(gca,'xtick',10:10:70,'xticklabel',['2040';'2050';'2060';'2070';'2080';'2090';'2100'])
title('Rangely','fontsize',12)
% legend('EU','MC')
set(gca,'fontsize',12)
subplot(3,4,9), plot(squeeze(cities(9,:,2,1)),'linewidth',2,'color',[0.5 0 0.5])
hold on
grid on
plot(squeeze(cities(9,:,2,2)),'linewidth',2,'color',[0.9 0 0.5])
axis([1 70 0 10])
set(gca,'xtick',10:10:70,'xticklabel',['2040';'2050';'2060';'2070';'2080';'2090';'2100'])
title('Canon City','fontsize',12)
% legend('EU','MC')
set(gca,'fontsize',12)
subplot(3,4,10), plot(squeeze(cities(10,:,2,1)),'linewidth',2,'color',[0.5 0 0.5])
hold on
grid on
plot(squeeze(cities(10,:,2,2)),'linewidth',2,'color',[0.9 0 0.5])
axis([1 70 0 10])
set(gca,'xtick',10:10:70,'xticklabel',['2040';'2050';'2060';'2070';'2080';'2090';'2100'])
title('Pueblo','fontsize',12)
% legend('EU','MC')
set(gca,'fontsize',12)
subplot(3,4,11), plot(squeeze(cities(11,:,2,1)),'linewidth',2,'color',[0.5 0 0.5])
hold on
grid on
plot(squeeze(cities(11,:,2,2)),'linewidth',2,'color',[0.9 0 0.5])
axis([1 70 0 10])
set(gca,'xtick',10:10:70,'xticklabel',['2040';'2050';'2060';'2070';'2080';'2090';'2100'])
title('Lamar','fontsize',12)
% legend('EU','MC')
set(gca,'fontsize',12)
subplot(3,4,12), plot(squeeze(cities(12,:,2,1)),'linewidth',2,'color',[0.5 0 0.5])
hold on
grid on
plot(squeeze(cities(12,:,2,2)),'linewidth',2,'color',[0.9 0 0.5])
axis([1 70 0 10])
set(gca,'xtick',10:10:70,'xticklabel',['2040';'2050';'2060';'2070';'2080';'2090';'2100'])
title('Boulder','fontsize',12)
legend('EU','MC')
set(gca,'fontsize',12)
sgtitle('Decadal Running CMIP6 Ensemble Mean LTIE Frequency SSP370 (2031-2100)')




figure; 
subplot(3,4,1), plot(squeeze(cities(1,:,3,1)),'linewidth',2,'color',[0.5 0 0.5])
hold on
grid on
plot(squeeze(cities(1,:,3,2)),'linewidth',2,'color',[0.9 0 0.5])
axis([1 70 0 1])
set(gca,'xtick',10:10:70,'xticklabel',['2040';'2050';'2060';'2070';'2080';'2090';'2100'])
title('Grand Junction','fontsize',12)
% legend('EU','MC')
set(gca,'fontsize',12)
subplot(3,4,2), plot(squeeze(cities(2,:,3,1)),'linewidth',2,'color',[0.5 0 0.5])
hold on
grid on
plot(squeeze(cities(2,:,3,2)),'linewidth',2,'color',[0.9 0 0.5])
axis([1 70 0 1])
set(gca,'xtick',10:10:70,'xticklabel',['2040';'2050';'2060';'2070';'2080';'2090';'2100'])
title('Delta','fontsize',12)
% legend('EU','MC')
set(gca,'fontsize',12)
subplot(3,4,3), plot(squeeze(cities(3,:,3,1)),'linewidth',2,'color',[0.5 0 0.5])
hold on
grid on
plot(squeeze(cities(3,:,3,2)),'linewidth',2,'color',[0.9 0 0.5])
axis([1 70 0 1])
set(gca,'xtick',10:10:70,'xticklabel',['2040';'2050';'2060';'2070';'2080';'2090';'2100'])
title('Paonia','fontsize',12)
% legend('EU','MC')
set(gca,'fontsize',12)
subplot(3,4,4), plot(squeeze(cities(4,:,3,1)),'linewidth',2,'color',[0.5 0 0.5])
hold on
grid on
plot(squeeze(cities(4,:,3,2)),'linewidth',2,'color',[0.9 0 0.5])
axis([1 70 0 1])
set(gca,'xtick',10:10:70,'xticklabel',['2040';'2050';'2060';'2070';'2080';'2090';'2100'])
title('Montrose','fontsize',12)
% legend('EU','MC')
set(gca,'fontsize',12)
subplot(3,4,5), plot(squeeze(cities(5,:,3,1)),'linewidth',2,'color',[0.5 0 0.5])
hold on
grid on
plot(squeeze(cities(5,:,3,2)),'linewidth',2,'color',[0.9 0 0.5])
axis([1 70 0 1])
set(gca,'xtick',10:10:70,'xticklabel',['2040';'2050';'2060';'2070';'2080';'2090';'2100'])
title('Cortez','fontsize',12)
% legend('EU','MC')
set(gca,'fontsize',12)
subplot(3,4,6), plot(squeeze(cities(6,:,3,1)),'linewidth',2,'color',[0.5 0 0.5])
hold on
grid on
plot(squeeze(cities(6,:,3,2)),'linewidth',2,'color',[0.9 0 0.5])
axis([1 70 0 1])
set(gca,'xtick',10:10:70,'xticklabel',['2040';'2050';'2060';'2070';'2080';'2090';'2100'])
title('Durango','fontsize',12)
% legend('EU','MC')
set(gca,'fontsize',12)
subplot(3,4,7), plot(squeeze(cities(7,:,3,1)),'linewidth',2,'color',[0.5 0 0.5])
hold on
grid on
plot(squeeze(cities(7,:,3,2)),'linewidth',2,'color',[0.9 0 0.5])
axis([1 70 0 1])
set(gca,'xtick',10:10:70,'xticklabel',['2040';'2050';'2060';'2070';'2080';'2090';'2100'])
title('Nucla','fontsize',12)
% legend('EU','MC')
set(gca,'fontsize',12)
subplot(3,4,8), plot(squeeze(cities(8,:,3,1)),'linewidth',2,'color',[0.5 0 0.5])
hold on
grid on
plot(squeeze(cities(8,:,3,2)),'linewidth',2,'color',[0.9 0 0.5])
axis([1 70 0 1])
set(gca,'xtick',10:10:70,'xticklabel',['2040';'2050';'2060';'2070';'2080';'2090';'2100'])
title('Rangely','fontsize',12)
% legend('EU','MC')
set(gca,'fontsize',12)
subplot(3,4,9), plot(squeeze(cities(9,:,3,1)),'linewidth',2,'color',[0.5 0 0.5])
hold on
grid on
plot(squeeze(cities(9,:,3,2)),'linewidth',2,'color',[0.9 0 0.5])
axis([1 70 0 1])
set(gca,'xtick',10:10:70,'xticklabel',['2040';'2050';'2060';'2070';'2080';'2090';'2100'])
title('Canon City','fontsize',12)
% legend('EU','MC')
set(gca,'fontsize',12)
subplot(3,4,10), plot(squeeze(cities(10,:,3,1)),'linewidth',2,'color',[0.5 0 0.5])
hold on
grid on
plot(squeeze(cities(10,:,3,2)),'linewidth',2,'color',[0.9 0 0.5])
axis([1 70 0 1])
set(gca,'xtick',10:10:70,'xticklabel',['2040';'2050';'2060';'2070';'2080';'2090';'2100'])
title('Pueblo','fontsize',12)
% legend('EU','MC')
set(gca,'fontsize',12)
subplot(3,4,11), plot(squeeze(cities(11,:,3,1)),'linewidth',2,'color',[0.5 0 0.5])
hold on
grid on
plot(squeeze(cities(11,:,3,2)),'linewidth',2,'color',[0.9 0 0.5])
axis([1 70 0 1])
set(gca,'xtick',10:10:70,'xticklabel',['2040';'2050';'2060';'2070';'2080';'2090';'2100'])
title('Lamar','fontsize',12)
% legend('EU','MC')
set(gca,'fontsize',12)
subplot(3,4,12), plot(squeeze(cities(12,:,3,1)),'linewidth',2,'color',[0.5 0 0.5])
hold on
grid on
plot(squeeze(cities(12,:,3,2)),'linewidth',2,'color',[0.9 0 0.5])
axis([1 70 0 1])
set(gca,'xtick',10:10:70,'xticklabel',['2040';'2050';'2060';'2070';'2080';'2090';'2100'])
title('Boulder','fontsize',12)
legend('EU','MC')
set(gca,'fontsize',12)
sgtitle('Decadal Running CMIP6 Ensemble Mean LTIE Frequency SSP585 (2031-2100)')

%% county map

h = figure; 
h.Position = [657 174 1020 749];
ax = usamap([36.9 41.1],[-109.1 -101.9]);
geoshow(counties,'facecolor','none')
hold on
for i = 1:length(counties)
    if str2num(counties(i).INTPTLAT) > 37 && str2num(counties(i).INTPTLAT) < 41
        if str2num(counties(i).INTPTLON) > -109 && str2num(counties(i).INTPTLON) < -102
             textm(str2num(counties(i).INTPTLAT), str2num(counties(i).INTPTLON), counties(i).NAME, ...
                'HorizontalAlignment', 'center', ...
                'FontSize', 7, ...
                'Color', [0.3 0.3 0.3]); % A dark gray color for better visibility
        end
    end
end
saveas(gcf,'GrapesPaper20.png')


h = figure; 
sgtitle('CMIP6 20th Percentile - 80th Percentile Fraction of LTIE Years SSP370')
% h.Position = [657 174 1020 749];
subplot(321), ax1 = usamap([36.6 41.4],[-109.4 -101.6]);
pos = [0.05	0.67 0.44 0.23];
    set(gca, 'Position', pos)
pcolorm(lat,lon,squeeze(mkav(:,:,2,1,1)) - squeeze(mkav(:,:,2,1,3)))
colorbar
clim([0 0.5])
geoshow(counties,'facecolor','none')
colormap(corrcmap(1001:2001,:))
geoshow(counties,'facecolor','none')
text(-0.1, -0.035, '(a)', 'Units', 'Normalized', 'VerticalAlignment',...
        'Top', 'HorizontalAlignment', 'Left', 'FontSize', 12, 'FontWeight', 'bold');
title('European Cultivars (2036-2065)')
mlabel off; plabel off; gridm off

subplot(322), ax2 = usamap([36.6 41.4],[-109.4 -101.6]);
pos = [0.55	0.67 0.44 0.23];
    set(gca, 'Position', pos)
pcolorm(lat,lon,squeeze(mkav(:,:,2,2,1)) - squeeze(mkav(:,:,2,2,3)))
colorbar
clim([0 0.5])
geoshow(counties,'facecolor','none')
colormap(corrcmap(1001:2001,:))
geoshow(counties,'facecolor','none')
text(-0.1, -0.035, '(b)', 'Units', 'Normalized', 'VerticalAlignment',...
        'Top', 'HorizontalAlignment', 'Left', 'FontSize', 12, 'FontWeight', 'bold');
title('European Cultivars (2071-2100)')
mlabel off; plabel off; gridm off

subplot(323), ax3 = usamap([36.6 41.4],[-109.4 -101.6]);
pos = [0.05	0.36 0.44 0.23];
    set(gca, 'Position', pos)
pcolorm(lat,lon,squeeze(hmkav(:,:,2,1,1)) - squeeze(hmkav(:,:,2,1,3)))
colorbar
clim([0 0.5])
geoshow(counties,'facecolor','none')
colormap(corrcmap(1001:2001,:))
geoshow(counties,'facecolor','none')
text(-0.1, -0.035, '(c)', 'Units', 'Normalized', 'VerticalAlignment',...
        'Top', 'HorizontalAlignment', 'Left', 'FontSize', 12, 'FontWeight', 'bold');
title('Medium Interspecific Cultivars (2036-2065)')
mlabel off; plabel off; gridm off

subplot(324), ax4 = usamap([36.6 41.4],[-109.4 -101.6]);
pos = [0.55	0.36 0.44 0.23];
    set(gca, 'Position', pos)
pcolorm(lat,lon,squeeze(hmkav(:,:,2,2,1)) - squeeze(hmkav(:,:,2,2,3)))
colorbar
clim([0 0.5])
geoshow(counties,'facecolor','none')
colormap(corrcmap(1001:2001,:))
geoshow(counties,'facecolor','none')
text(-0.1, -0.035, '(d)', 'Units', 'Normalized', 'VerticalAlignment',...
        'Top', 'HorizontalAlignment', 'Left', 'FontSize', 12, 'FontWeight', 'bold');
title('Medium Interspecific Cultivars (2071-2100)')
mlabel off; plabel off; gridm off

subplot(325), ax5 = usamap([36.6 41.4],[-109.4 -101.6]);
pos = [0.05	0.05 0.44 0.23];
    set(gca, 'Position', pos)
pcolorm(lat,lon,squeeze(cmkav(:,:,2,1,1)) - squeeze(cmkav(:,:,2,1,3)))
colorbar
clim([0 0.5])
geoshow(counties,'facecolor','none')
colormap(corrcmap(1001:2001,:))
geoshow(counties,'facecolor','none')
text(-0.1, -0.035, '(e)', 'Units', 'Normalized', 'VerticalAlignment',...
        'Top', 'HorizontalAlignment', 'Left', 'FontSize', 12, 'FontWeight', 'bold');
title('Hardy Interspecific Cultivars (2036-2065)')
mlabel off; plabel off; gridm off

subplot(326), ax6 = usamap([36.6 41.4],[-109.4 -101.6]);
pos = [0.55	0.05 0.44 0.23];
    set(gca, 'Position', pos)
pcolorm(lat,lon,squeeze(cmkav(:,:,2,2,1)) - squeeze(cmkav(:,:,2,2,3)))
colorbar
clim([0 0.5])
geoshow(counties,'facecolor','none')
colormap(corrcmap(1001:2001,:))
geoshow(counties,'facecolor','none')
text(-0.1, -0.035, '(f)', 'Units', 'Normalized', 'VerticalAlignment',...
        'Top', 'HorizontalAlignment', 'Left', 'FontSize', 12, 'FontWeight', 'bold');
title('Hardy Interspecific Cultivars (2071-2100)')
mlabel off; plabel off; gridm off



h = figure; 
sgtitle('CMIP6 20th Percentile - 80th Percentile Fraction of LTIE Years SSP245')
% h.Position = [657 174 1020 749];
subplot(321), ax1 = usamap([36.6 41.4],[-109.4 -101.6]);
pos = [0.05	0.67 0.44 0.23];
    set(gca, 'Position', pos)
pcolorm(lat,lon,squeeze(mkav(:,:,1,1,1)) - squeeze(mkav(:,:,1,1,3)))
colorbar
clim([0 0.5])
geoshow(counties,'facecolor','none')
colormap(corrcmap(1001:2001,:))
geoshow(counties,'facecolor','none')
text(-0.1, -0.035, '(a)', 'Units', 'Normalized', 'VerticalAlignment',...
        'Top', 'HorizontalAlignment', 'Left', 'FontSize', 12, 'FontWeight', 'bold');
title('European Cultivars (2036-2065)')
mlabel off; plabel off; gridm off

subplot(322), ax2 = usamap([36.6 41.4],[-109.4 -101.6]);
pos = [0.55	0.67 0.44 0.23];
    set(gca, 'Position', pos)
pcolorm(lat,lon,squeeze(mkav(:,:,1,2,1)) - squeeze(mkav(:,:,1,2,3)))
colorbar
clim([0 0.5])
geoshow(counties,'facecolor','none')
colormap(corrcmap(1001:2001,:))
geoshow(counties,'facecolor','none')
text(-0.1, -0.035, '(b)', 'Units', 'Normalized', 'VerticalAlignment',...
        'Top', 'HorizontalAlignment', 'Left', 'FontSize', 12, 'FontWeight', 'bold');
title('European Cultivars (2071-2100)')
mlabel off; plabel off; gridm off

subplot(323), ax3 = usamap([36.6 41.4],[-109.4 -101.6]);
pos = [0.05	0.36 0.44 0.23];
    set(gca, 'Position', pos)
pcolorm(lat,lon,squeeze(hmkav(:,:,1,1,1)) - squeeze(hmkav(:,:,1,1,3)))
colorbar
clim([0 0.5])
geoshow(counties,'facecolor','none')
colormap(corrcmap(1001:2001,:))
geoshow(counties,'facecolor','none')
text(-0.1, -0.035, '(c)', 'Units', 'Normalized', 'VerticalAlignment',...
        'Top', 'HorizontalAlignment', 'Left', 'FontSize', 12, 'FontWeight', 'bold');
title('Medium Interspecific Cultivars (2036-2065)')
mlabel off; plabel off; gridm off

subplot(324), ax4 = usamap([36.6 41.4],[-109.4 -101.6]);
pos = [0.55	0.36 0.44 0.23];
    set(gca, 'Position', pos)
pcolorm(lat,lon,squeeze(hmkav(:,:,1,2,1)) - squeeze(hmkav(:,:,1,2,3)))
colorbar
clim([0 0.5])
geoshow(counties,'facecolor','none')
colormap(corrcmap(1001:2001,:))
geoshow(counties,'facecolor','none')
text(-0.1, -0.035, '(d)', 'Units', 'Normalized', 'VerticalAlignment',...
        'Top', 'HorizontalAlignment', 'Left', 'FontSize', 12, 'FontWeight', 'bold');
title('Medium Interspecific Cultivars (2071-2100)')
mlabel off; plabel off; gridm off

subplot(325), ax5 = usamap([36.6 41.4],[-109.4 -101.6]);
pos = [0.05	0.05 0.44 0.23];
    set(gca, 'Position', pos)
pcolorm(lat,lon,squeeze(cmkav(:,:,1,1,1)) - squeeze(cmkav(:,:,1,1,3)))
colorbar
clim([0 0.5])
geoshow(counties,'facecolor','none')
colormap(corrcmap(1001:2001,:))
geoshow(counties,'facecolor','none')
text(-0.1, -0.035, '(e)', 'Units', 'Normalized', 'VerticalAlignment',...
        'Top', 'HorizontalAlignment', 'Left', 'FontSize', 12, 'FontWeight', 'bold');
title('Hardy Interspecific Cultivars (2036-2065)')
mlabel off; plabel off; gridm off

subplot(326), ax6 = usamap([36.6 41.4],[-109.4 -101.6]);
pos = [0.55	0.05 0.44 0.23];
    set(gca, 'Position', pos)
pcolorm(lat,lon,squeeze(cmkav(:,:,1,2,1)) - squeeze(cmkav(:,:,1,2,3)))
colorbar
clim([0 0.5])
geoshow(counties,'facecolor','none')
colormap(corrcmap(1001:2001,:))
geoshow(counties,'facecolor','none')
text(-0.1, -0.035, '(f)', 'Units', 'Normalized', 'VerticalAlignment',...
        'Top', 'HorizontalAlignment', 'Left', 'FontSize', 12, 'FontWeight', 'bold');
title('Hardy Interspecific Cultivars (2071-2100)')
mlabel off; plabel off; gridm off

%% sick box plot

data = randn(18,25).*linspace(1,2,25);
%Palisade
data(:,25) = squeeze(kavN(31,11,:));
data(:,24) = squeeze(kavM(31,11,1,:));
data(:,23) = squeeze(kavM(31,11,2,:));
data(:,22) = squeeze(kavL(31,11,1,:));
data(:,21) = squeeze(kavL(31,11,2,:));
%West Elks
data(:,20) = squeeze(kavN(30,22,:));
data(:,19) = squeeze(kavM(30,22,1,:));
data(:,18) = squeeze(kavM(30,22,2,:));
data(:,17) = squeeze(kavL(30,22,1,:));
data(:,16) = squeeze(kavL(30,22,2,:));
%Cortez
data(:,15) = squeeze(kavN(9,7,:));
data(:,14) = squeeze(kavM(9,7,1,:));
data(:,13) = squeeze(kavM(9,7,2,:));
data(:,12) = squeeze(kavL(9,7,1,:));
data(:,11) = squeeze(kavL(9,7,2,:));
%Canon City
data(:,10) = squeeze(kavN(25,62,:));
data(:,9) = squeeze(kavM(25,62,1,:));
data(:,8) = squeeze(kavM(25,62,2,:));
data(:,7) = squeeze(kavL(25,62,1,:));
data(:,6) = squeeze(kavL(25,62,2,:));
%Boulder
data(:,5) = squeeze(kavN(50,62,:));
data(:,4) = squeeze(kavM(50,62,1,:));
data(:,3) = squeeze(kavM(50,62,2,:));
data(:,2) = squeeze(kavL(50,62,1,:));
data(:,1) = squeeze(kavL(50,62,2,:));
x0 = mat2cell(data,18,[5 5 5 5 5]); 
bpColors = cool(5);
% figure('Position',[400 75 600 300])
figure; tiledlayout(3,1,'TileSpacing','compact','Padding','none')
nexttile
h = boxplotGroup(x0, 'PrimaryLabels', {'H',...
    'MC2','MC3','LC2','LC3'}, ...
'SecondaryLabels',{}, ...
'GroupLabelType','Vertical', 'PlotStyle','Compact',...
'BoxStyle','filled','Colors',bpColors,'GroupType','withinGroups');
% set(h.xline,'LabelHorizontalAlignment','right')
% set(h.xline,'LabelVerticalAlignment','top')
medOuter = findobj(h.boxplotGroup,'tag','MedianOuter');
set(medOuter,'MarkerFaceColor', 'k')
medInner = findobj(h.boxplotGroup,'tag','MedianInner');
set(medInner,'MarkerEdgeColor', 'w')
outliers = findobj(h.boxplotGroup,'Tag','Outliers');
set(outliers, 'Marker','*')
set(gca,'ytick',[0 0.2 0.4 0.6 0.8 1])
ylim([0 1])
set(findobj(h.boxplotGroup,'tag','Whisker'),'LineWidth',1)
% h.axis.XTickLabelRotation = 90; 
h.axis.XAxis.FontName = 'fixedwidth';
h.axis.XAxis.FontWeight = 'bold';
% groupX = [cell2mat(get(h.xline,'value'));max(xlim(h.axis))];
% yl = ylim(h.axis);
% ph = gobjects(1,numel(groupX)-1);
% for g = 1:numel(groupX)-1
%     ph(g) = patch(h.axis, ...
%         groupX(g+[0,1,1,0]),...
%         yl([1,1,2,2]),...
%         bpColors(g,:),...
%         'FaceAlpha',0.1,...
%         'LineStyle','none');
% end
% uistack(ph,'bottom')
% h.axis.YGrid = 'on';
title('European Cultivars','fontsize',14)
set(gca,'fontsize',12)
text(0.01, 0.95, '(a)', 'Units', 'Normalized', 'VerticalAlignment', 'top', 'FontWeight', 'bold', 'FontSize', 12);
text(0.16,0.95,'GV', 'Units', 'Normalized', 'VerticalAlignment', 'top','FontSize', 12);
text(0.36,0.95,'WE', 'Units', 'Normalized', 'VerticalAlignment', 'top','FontSize', 12);
text(0.56,0.95,'CZ', 'Units', 'Normalized', 'VerticalAlignment', 'top','FontSize', 12);
text(0.76,0.95,'CC', 'Units', 'Normalized', 'VerticalAlignment', 'top','FontSize', 12);
text(0.96,0.95,'BO', 'Units', 'Normalized', 'VerticalAlignment', 'top','FontSize', 12);

data(:,25) = squeeze(hkavN(31,11,:));
data(:,24) = squeeze(hkavM(31,11,1,:));
data(:,23) = squeeze(hkavM(31,11,2,:));
data(:,22) = squeeze(hkavL(31,11,1,:));
data(:,21) = squeeze(hkavL(31,11,2,:));
%West Elks
data(:,20) = squeeze(hkavN(30,22,:));
data(:,19) = squeeze(hkavM(30,22,1,:));
data(:,18) = squeeze(hkavM(30,22,2,:));
data(:,17) = squeeze(hkavL(30,22,1,:));
data(:,16) = squeeze(hkavL(30,22,2,:));
%Cortez
data(:,15) = squeeze(hkavN(9,7,:));
data(:,14) = squeeze(hkavM(9,7,1,:));
data(:,13) = squeeze(hkavM(9,7,2,:));
data(:,12) = squeeze(hkavL(9,7,1,:));
data(:,11) = squeeze(hkavL(9,7,2,:));
%Canon City
data(:,10) = squeeze(hkavN(25,62,:));
data(:,9) = squeeze(hkavM(25,62,1,:));
data(:,8) = squeeze(hkavM(25,62,2,:));
data(:,7) = squeeze(hkavL(25,62,1,:));
data(:,6) = squeeze(hkavL(25,62,2,:));
%Boulder
data(:,5) = squeeze(hkavN(50,62,:));
data(:,4) = squeeze(hkavM(50,62,1,:));
data(:,3) = squeeze(hkavM(50,62,2,:));
data(:,2) = squeeze(hkavL(50,62,1,:));
data(:,1) = squeeze(hkavL(50,62,2,:));
x0 = mat2cell(data,18,[5 5 5 5 5]); 
bpColors = cool(5);
% figure('Position',[400 75 600 300])
nexttile
h = boxplotGroup(x0, 'PrimaryLabels', {'H',...
    'MC2','MC3','LC2','LC3'}, ...
'SecondaryLabels',{}, ...
'GroupLabelType','Vertical', 'PlotStyle','Compact',...
'BoxStyle','filled','Colors',bpColors,'GroupType','withinGroups');
% set(h.xline,'LabelHorizontalAlignment','right')
% set(h.xline,'LabelVerticalAlignment','top')
medOuter = findobj(h.boxplotGroup,'tag','MedianOuter');
set(medOuter,'MarkerFaceColor', 'k')
medInner = findobj(h.boxplotGroup,'tag','MedianInner');
set(medInner,'MarkerEdgeColor', 'w')
outliers = findobj(h.boxplotGroup,'Tag','Outliers');
set(outliers, 'Marker','*')
set(findobj(h.boxplotGroup,'tag','Whisker'),'LineWidth',1)
% h.axis.XTickLabelRotation = 90; 
set(gca,'ytick',[0 0.2 0.4 0.6 0.8 1])
ylim([0 1])
h.axis.XAxis.FontName = 'fixedwidth';
h.axis.XAxis.FontWeight = 'bold';
% groupX = [cell2mat(get(h.xline,'value'));max(xlim(h.axis))];
% yl = ylim(h.axis);
% ph = gobjects(1,numel(groupX)-1);
% for g = 1:numel(groupX)-1
%     ph(g) = patch(h.axis, ...
%         groupX(g+[0,1,1,0]),...
%         yl([1,1,2,2]),...
%         bpColors(g,:),...
%         'FaceAlpha',0.1,...
%         'LineStyle','none');
% end
% uistack(ph,'bottom')
% h.axis.YGrid = 'on';
title('Medium Interspecific Cultivars','fontsize',14)
set(gca,'fontsize',12)
text(0.01, 0.95, '(b)', 'Units', 'Normalized', 'VerticalAlignment', 'top', 'FontWeight', 'bold', 'FontSize', 12);
text(0.16,0.95,'GV', 'Units', 'Normalized', 'VerticalAlignment', 'top','FontSize', 12);
text(0.36,0.95,'WE', 'Units', 'Normalized', 'VerticalAlignment', 'top','FontSize', 12);
text(0.56,0.95,'CZ', 'Units', 'Normalized', 'VerticalAlignment', 'top','FontSize', 12);
text(0.76,0.95,'CC', 'Units', 'Normalized', 'VerticalAlignment', 'top','FontSize', 12);
text(0.96,0.95,'BO', 'Units', 'Normalized', 'VerticalAlignment', 'top','FontSize', 12);

data(:,25) = squeeze(ckavN(31,11,:));
data(:,24) = squeeze(ckavM(31,11,1,:));
data(:,23) = squeeze(ckavM(31,11,2,:));
data(:,22) = squeeze(ckavL(31,11,1,:));
data(:,21) = squeeze(ckavL(31,11,2,:));
%West Elks
data(:,20) = squeeze(ckavN(30,22,:));
data(:,19) = squeeze(ckavM(30,22,1,:));
data(:,18) = squeeze(ckavM(30,22,2,:));
data(:,17) = squeeze(ckavL(30,22,1,:));
data(:,16) = squeeze(ckavL(30,22,2,:));
%Cortez
data(:,15) = squeeze(ckavN(9,7,:));
data(:,14) = squeeze(ckavM(9,7,1,:));
data(:,13) = squeeze(ckavM(9,7,2,:));
data(:,12) = squeeze(ckavL(9,7,1,:));
data(:,11) = squeeze(ckavL(9,7,2,:));
%Canon City
data(:,10) = squeeze(ckavN(25,62,:));
data(:,9) = squeeze(ckavM(25,62,1,:));
data(:,8) = squeeze(ckavM(25,62,2,:));
data(:,7) = squeeze(ckavL(25,62,1,:));
data(:,6) = squeeze(ckavL(25,62,2,:));
%Boulder
data(:,5) = squeeze(ckavN(50,62,:));
data(:,4) = squeeze(ckavM(50,62,1,:));
data(:,3) = squeeze(ckavM(50,62,2,:));
data(:,2) = squeeze(ckavL(50,62,1,:));
data(:,1) = squeeze(ckavL(50,62,2,:));
x0 = mat2cell(data,18,[5 5 5 5 5]); 
bpColors = cool(5);
% figure('Position',[400 75 600 300])
nexttile
h = boxplotGroup(x0, 'PrimaryLabels', {'H',...
    'MC2','MC3','LC2','LC3'}, ...
'SecondaryLabels',{}, ...
'GroupLabelType','Vertical', 'PlotStyle','Compact',...
'BoxStyle','filled','Colors',bpColors,'GroupType','withinGroups');
% set(h.xline,'LabelHorizontalAlignment','right')
% set(h.xline,'LabelVerticalAlignment','top')
medOuter = findobj(h.boxplotGroup,'tag','MedianOuter');
set(medOuter,'MarkerFaceColor', 'k')
medInner = findobj(h.boxplotGroup,'tag','MedianInner');
set(medInner,'MarkerEdgeColor', 'w')
outliers = findobj(h.boxplotGroup,'Tag','Outliers');
set(outliers, 'Marker','*')
set(findobj(h.boxplotGroup,'tag','Whisker'),'LineWidth',1)
% h.axis.XTickLabelRotation = 90; 
set(gca,'ytick',[0 0.2 0.4 0.6 0.8 1])
ylim([0 1])
h.axis.XAxis.FontName = 'fixedwidth';
h.axis.XAxis.FontWeight = 'bold';
% groupX = [cell2mat(get(h.xline,'value'));max(xlim(h.axis))];
% yl = ylim(h.axis);
% ph = gobjects(1,numel(groupX)-1);
% for g = 1:numel(groupX)-1
%     ph(g) = patch(h.axis, ...
%         groupX(g+[0,1,1,0]),...
%         yl([1,1,2,2]),...
%         bpColors(g,:),...
%         'FaceAlpha',0.1,...
%         'LineStyle','none');
% end
% uistack(ph,'bottom')
% h.axis.YGrid = 'on';
title('Cold Hardy Interspecific Cultivars','fontsize',14)
set(gca,'fontsize',12)
sgtitle('Climate Model LTIEY Fraction Spread')
text(0.01, 0.95, '(c)', 'Units', 'Normalized', 'VerticalAlignment', 'top', 'FontWeight', 'bold', 'FontSize', 12);
text(0.16,0.95,'GV', 'Units', 'Normalized', 'VerticalAlignment', 'top','FontSize', 12);
text(0.36,0.95,'WE', 'Units', 'Normalized', 'VerticalAlignment', 'top','FontSize', 12);
text(0.56,0.95,'CZ', 'Units', 'Normalized', 'VerticalAlignment', 'top','FontSize', 12);
text(0.76,0.95,'CC', 'Units', 'Normalized', 'VerticalAlignment', 'top','FontSize', 12);
text(0.96,0.95,'BO', 'Units', 'Normalized', 'VerticalAlignment', 'top','FontSize', 12);


