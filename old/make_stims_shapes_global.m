clear all
close all
addpath(genpath('\\vs03\vs03-vandc-2\Object_attention\Shapes\_code\code_utils'));

monkey = 'monkeyN';

RFs_array = ['\\vs03\vs03-vandc-2\Object_attention\Shapes\_stims\',monkey,'\RFs\'];
animals_dir = ['\\10.41.52.130\VS03-VandC-2\Object_attention\Shapes\_stims\',monkey,'\pngs\'];
imgList = dir(fullfile(animals_dir,'*bw.png'));
imgList = {imgList(:).name};
th_c = 6.5; % min cone will be ~1dva in diameter
gc_th = 1;

% dist_2nd_cues = 7*25;
arrays = [2,3,4,5,8,9,10];
HX = 1024/2;
HY = 768/2;

tetha = 0:pi/180:2*pi;
for i = 1:length(imgList)
    I = imread([animals_dir,imgList{i}]);
    I = im2bw(I);
    I = flipdim(I,1);
    [all_centers, all_radii, X, Y] = growth_cones_filling(I,th_c,0);
    gc_graph  = growth_cones_graph(I, all_centers, all_radii);
    old_centers = all_centers;
    all_centers(:,1) = all_centers(:,1) - HX;
    all_centers(:,2) = all_centers(:,2) - HY;
    X = X - HX;
    Y = Y - HY;    
    close all
    plot(X,Y,'k','LineWidth',2)
    hold on
    viscircles(all_centers,all_radii);
    set(gca,'DataAspectRatio', [1 1 1]);
    axis off
    title('Pick the 1st cue');
    
    [s(1),s(2)] = getpts;
    close all
    
    which_s = find(sqrt((s(1)-all_centers(:,1)).^2+(s(2)-all_centers(:,2)).^2)<all_radii');
    s = all_centers(which_s,:);
    
    plot(X,Y,'k','LineWidth',2)
    hold on
    viscircles(all_centers,all_radii);
    scatter(all_centers(:,1),all_centers(:,2),'filled');
    scatter(s(1),s(2),'filled')
    set(gca,'DataAspectRatio', [1 1 1]);
    axis off
    
    disp('pause')
    pause
    close all
    all_s = [];
    all_t = [];
    all_t2 = [];
    all_gc = [];
    for j = 1:length(all_radii)
        clear t gc_dist
        t = all_centers(j,:);
        gc_dist = growth_cones_distance(old_centers(which_s,:), old_centers(j,:), gc_graph, old_centers, all_radii);
        if gc_dist > gc_th

            dist_cue_temp = sqrt(sum((t).^2));
            xcircle = dist_cue_temp * cos(tetha);
            ycircle = dist_cue_temp * sin(tetha);
%             xcircle_fix = dist_2nd_cues * cos(tetha)+ t(1);
%             ycircle_fix = dist_2nd_cues * sin(tetha)+ t(2);
            dist_cues = sqrt(((t(1)-s(1)).^2 + (t(2)-s(2)).^2));
            xcircle_fix_cue = dist_cues * cos(tetha)+ s(1);
            ycircle_fix_cue = dist_cues * sin(tetha)+ s(2);
            
            plot(X,Y,'k','LineWidth',2)
            hold on
            scatter(s(1),s(2),'filled')
            scatter(t(1),t(2),'filled')
            scatter(0,0,'filled')
%             scatter(all_t2(:,1),all_t2(:,2),'filled');
%             plot(xcircle_fix, ycircle_fix);
            plot(xcircle, ycircle);
            plot(xcircle_fix_cue, ycircle_fix_cue);
            set(gca,'DataAspectRatio', [1 1 1]);
            is_ok = input('ok?');
            if is_ok
                clear alt idx_2nd t2
                [alt(:,1),alt(:,2)] = circcirc(s(1),s(2),dist_cues,0,0,dist_cue_temp);
                idx_2nd = find(sum(abs(alt'-t'))>1);
                t2 = alt(idx_2nd,:);
                all_s = [all_s; s];
                all_t = [all_t; t];
                all_t2 = [all_t2; t2];
                all_gc = [all_gc; gc_dist];
%                 scatter(t2(1),t2(2),'filled')
%                 disp('pause')
%                 pause
                close all
            else
                close all
            end
        end
    end
    scatter(all_t(:,1),all_t(:,2),'filled');
    hold on
    scatter(all_t2(:,1),all_t2(:,2),'filled');
    plot(X,Y,'k','LineWidth',2)
    hold on
    scatter(s(1),s(2),'filled')
    set(gca,'DataAspectRatio', [1 1 1]);
    disp('pause')
    pause
    close all
end
