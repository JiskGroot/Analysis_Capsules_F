clear all
monkey = 'monkeyN';
stim_dir = ['\\vs03\vs03-vandc-2\Object_attention\Shapes\_stims\',monkey,'\'];
logs_dir = ['\\vs03\vs03-vandc-2\Object_attention\Shapes\',monkey,'\_logs\'];
filename = [logs_dir,'RANDTAB_shapes_',monkey,'.mat'];
makerand = 1;
nreps = 48;
RFs_array = ['\\vs03\vs03-vandc-2\Object_attention\Shapes\_stims\',monkey,'\RFs\'];
arrays_notsel = 3;

temp_filename = ['\\vs03\vs03-vandc-2\Object_attention\Shapes\_stims\',monkey,'\_temps\TEMP_shapes_fixed.mat'];
load(temp_filename,'all_coords');
gc_conditions = [2,4,6];
arrays = [2,3,4,5,8,9,10,101];
rgb{1} = [.6 .6 .7];
rgb{2} = [.6 .62 .47];
p = 1;
tetha = 0:pi/180:2*pi;
for array = arrays
    disp(['%%% %%% Array ',num2str(array)])
    name_array = ['array_',num2str(array)];
    if ~ismember(array,arrays_notsel)
        load([RFs_array,'array',num2str(array),'_good_rfs_selection.mat'])
        temp_cents = nanmedian([centrex(fin_goods);centrey(fin_goods)],2);
        array_RF_x  = temp_cents(1);
        array_RF_y  = temp_cents(2);
        array_RF_radius  = median(mean([szx(fin_goods);szy(fin_goods)]))/2;
    else
        load([RFs_array,'array',num2str(array),'_good_rfs.mat'])
        temp_cents = nanmedian([centrex;centrey],2);
        array_RF_x  = temp_cents(1);
        array_RF_y  = temp_cents(2);
        array_RF_radius  = median(mean([szx;szy]))/2;
    end
    xcircle_RF = array_RF_radius * cos(tetha) + array_RF_x+1024/2;
    ycircle_RF = array_RF_radius * sin(tetha) + 768/2-array_RF_y;
    figure;
    for c = 1:length(gc_conditions)
        cones = gc_conditions(c);
        disp(['%%% Cone ',num2str(cones)])
        name_c = ['cones_',num2str(cones)];
        if isfield(all_coords.(name_array),name_c)
            coords = all_coords.(name_array).(name_c){1};
            class = coords.idx_fig;
            for fg = 1%:2
                temp_s = coords.s;
                if fg == 1
                    temp_t = coords.t_back;
                    temp_t2 = coords.t_fig;
                else
                    temp_t = coords.t_fig;
                    temp_t2 = coords.t_back;
                end
                
                for col = 1%:2
                    final = coords.stims{col};
                    %                     imwrite(final,[stim_dir,'\',sprintf('%03.0f.bmp', p)]);
                    subplot(1,3,c)
                    final_t = final;
                    final_t(final==0) = 0.5;
                    imshow(final_t)
                    hold on
                    title(['array: ',mat2str(array),'; cones: ',mat2str(cones)])
                    plot(xcircle_RF, ycircle_RF,'g','LineWidth',2);
                    if fg == 1
                        plot([temp_s(1)+1024/2 temp_t(1)+1024/2],[768/2-temp_s(2) 768/2-temp_t(2)],'LineWidth',10,'Color',rgb{2})
                    else
                        plot([temp_s(1)+1024/2 temp_t2(1)+1024/2],[768/2-temp_s(2) 768/2-temp_t2(2)],'LineWidth',10,'Color',rgb{2})
                    end
                    scatter(1024/2,768/2,'filled','r')
                    scatter(temp_s(1)+1024/2,768/2-temp_s(2),50,'filled','y')
                    scatter(temp_t(1)+1024/2,768/2-temp_t(2),50,'filled','y')
                    scatter(temp_t2(1)+1024/2,768/2-temp_t2(2),50,'filled','y')
                    xlim([250 850])
                    ylim([150 650])
                    drawnow
%                     saveas(gcf,[name_array,'_',name_c,'.png'])
                    pause(1)
                    ALLMAT(p,:) = [p array cones fg class col];
                    name_p = ['stim_',num2str(p)];
                    ALLCOORDS.(name_p).s = temp_s;
                    ALLCOORDS.(name_p).t_fig = temp_t;
                    ALLCOORDS.(name_p).t_back = temp_t2;
                    pause(1)
                    p = p+1;
                end
            end
        end
    end
end
%
% ALLMAT_reps = [];
% for i = 1:nreps
%     ALLMAT_reps = [ALLMAT_reps; ALLMAT];
% end
% if makerand
%
%     perm_idx = randperm(length(ALLMAT_reps),length(ALLMAT_reps));
%     RANDTAB = ALLMAT_reps(perm_idx,:);
% else
%     RANDTAB = ALLMAT_reps;
% end
% save(filename,'ALLMAT','RANDTAB','ALLCOORDS','ALLMAT_reps','perm_idx');
%

