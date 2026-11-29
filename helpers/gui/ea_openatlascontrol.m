function ea_openatlascontrol(hobj, ev, atlases, resultfig, options)
atlassurfs = getappdata(resultfig, 'atlassurfs');
colorbuttons = getappdata(resultfig, 'colorbuttons');
labelbutton = getappdata(resultfig, 'labelbutton');
atlaslabels = getappdata(resultfig, 'atlaslabels');
app = ea_atlasselect(colorbuttons, atlassurfs, atlases, options, resultfig, labelbutton, atlaslabels);
if isa(app, 'ea_atlasselect') && isvalid(app) && isgraphics(app.UIFigure)
    aswin = app.UIFigure;
else
    aswin = app;
end
if isgraphics(aswin)
    set(aswin, 'Visible', options.d3.verbose);
    setappdata(resultfig, 'aswin', aswin);
end
