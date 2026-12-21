# elements_gui.py

# Copyright (c) 2005-2027, Christoph Gohlke
# All rights reserved.
#
# Redistribution and use in source and binary forms, with or without
# modification, are permitted provided that the following conditions are met:
#
# 1. Redistributions of source code must retain the above copyright notice,
#    this list of conditions and the following disclaimer.
#
# 2. Redistributions in binary form must reproduce the above copyright notice,
#    this list of conditions and the following disclaimer in the documentation
#    and/or other materials provided with the distribution.
#
# 3. Neither the name of the copyright holder nor the names of its
#    contributors may be used to endorse or promote products derived from
#    this software without specific prior written permission.
#
# THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS"
# AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE
# IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE
# ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS BE
# LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR
# CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF
# SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS
# INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN
# CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE)
# ARISING IN ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE
# POSSIBILITY OF SUCH DAMAGE.

# Any code or documentation derived from this source or its documentation,
# including ports, translations, and reimplementations, whether produced by
# humans or AI, MUST retain the above copyright notice and the license text.

"""Periodic Table of Elements desktop application.

Run the application::

    python -m molmass.elements_gui

"""

from __future__ import annotations

import math
import os
import webbrowser

import wx
from wx.lib import buttons, stattext

try:
    from .elements import ELEMENTS, SERIES, __version__
except ImportError:
    from elements import ELEMENTS, SERIES, __version__


class MainApp(wx.App):
    """Main application."""

    name = 'Periodic Table of Elements'
    version = __version__
    website = 'https://www.cgohlke.com'
    copyright = 'Christoph Gohlke'
    icon = os.path.join(os.path.dirname(__file__), 'icon.png')

    def OnInit(self):
        self._lognull = wx.LogNull()
        mainframe = MainFrame(None, -1)
        self.SetTopWindow(mainframe)
        if wx.Platform != '__WXMAC__':
            mainframe.Centre()
        mainframe.ApplyLayout(False)
        mainframe.Show()
        return True


class MainFrame(wx.Frame):
    """Main application window."""

    def __init__(self, *args, **kwds):
        kwds['style'] = (
            wx.DEFAULT_DIALOG_STYLE | wx.MINIMIZE_BOX | wx.TAB_TRAVERSAL
        )
        wx.Frame.__init__(self, *args, **kwds)
        self.selected = -1
        border = self.FromDIP(BORDER)

        self.SetTitle(MainApp.name)
        if os.path.exists(MainApp.icon):
            icon = wx.Icon()
            icon.CopyFromBitmap(wx.Bitmap(MainApp.icon, wx.BITMAP_TYPE_ANY))
            self.SetIcon(icon)
        self.SetBackgroundColour(
            wx.SystemSettings.GetColour(wx.SYS_COLOUR_3DFACE)
        )

        # create menu
        self.menu = wx.MenuBar()
        self.SetMenuBar(self.menu)
        menu = wx.Menu()
        menu.Append(wx.ID_EXIT, 'Exit', 'Exit the application', wx.ITEM_NORMAL)
        self.menu.Append(menu, 'File')
        menu = wx.Menu()
        menu.Append(
            wx.ID_COPY,
            'Copy\tCtrl+C',
            'Copy selected element to the clipboard',
            wx.ITEM_NORMAL,
        )
        self.menu.Append(menu, 'Edit')
        menu = wx.Menu()
        menu.Append(
            wx.ID_VIEW_DETAILS,
            'Details',
            'Show or hide details',
            wx.ITEM_CHECK,
        )
        self.menu.Append(menu, 'View')
        menu = wx.Menu()
        id_wikipedia = wx.NewIdRef()
        id_webelements = wx.NewIdRef()
        id_website = wx.NewIdRef()
        menu.Append(
            id_wikipedia,
            'Wikipedia',
            'Open Wikipedia page of selected element',
            wx.ITEM_NORMAL,
        )
        menu.Append(
            id_webelements,
            'WebElements',
            'Open WebElements page of selected element',
            wx.ITEM_NORMAL,
        )
        menu.AppendSeparator()
        menu.Append(
            id_website,
            'Website',
            'Open website of the program',
            wx.ITEM_NORMAL,
        )
        menu.Append(
            wx.ID_ABOUT,
            'About...',
            'Display information about the program',
            wx.ITEM_NORMAL,
        )
        self.menu.Append(menu, 'Help')

        # create panels and controls
        self.notebook = wx.Notebook(self, -1, style=0)
        self.description = DescriptionPanel(self.notebook, -1)
        self.details = DetailsPanel(self.notebook, -1)
        self.table = PeriodicPanel(self, -1)
        self.disclose = DisclosureCtrl(self.table, -1, '')
        self.table.AddCtrl(self.disclose)
        self.notebook.AddPage(self.details, 'Properties')
        self.notebook.AddPage(self.description, 'Description')

        # event bindings
        self.Bind(wx.EVT_MENU, self.OnExit, id=wx.ID_EXIT)
        self.Bind(wx.EVT_MENU, self.OnCopy, id=wx.ID_COPY)
        self.Bind(wx.EVT_MENU, self.OnDetails, id=wx.ID_VIEW_DETAILS)
        self.Bind(wx.EVT_MENU, self.OnAbout, id=wx.ID_ABOUT)
        self.Bind(wx.EVT_MENU, self.OnWikipedia, id=id_wikipedia)
        self.Bind(wx.EVT_MENU, self.OnWebElements, id=id_webelements)
        self.Bind(wx.EVT_MENU, self.OnWebsite, id=id_website)
        self.Bind(EVT_ELE_CHANGED, self.OnSelect, self.table)
        self.Bind(EVT_ELE_CHANGED, self.OnSelect, self.details)
        self.Bind(wx.EVT_BUTTON, self.OnDetails, self.disclose)

        # create sizers
        self.sizer = wx.BoxSizer(wx.VERTICAL)
        self.sizer.Add(
            self.table,
            1,
            wx.LEFT | wx.TOP | wx.RIGHT | wx.EXPAND | wx.ADJUST_MINSIZE,
            # wx.ALIGN_CENTER_HORIZONTAL |
            self.FromDIP(BORDER - 5),
        )
        self.sizer.Add((border, border))
        self.sizer.Add(
            self.notebook,
            0,
            wx.LEFT | wx.RIGHT | wx.BOTTOM | wx.EXPAND |
            # wx.ALIGN_CENTER_HORIZONTAL | wx.ALIGN_CENTER_VERTICAL |
            wx.ADJUST_MINSIZE,
            border,
        )

        self.notebook.SetSelection(0)
        self.SetAutoLayout(True)
        self.SetSizerAndFit(self.sizer, True)
        self.sizer.SetSizeHints(self)
        self.ApplyLayout(True)
        self.SetSelection(0)

    def ApplyLayout(self, show=False):
        self.show_info = show
        self.sizer.Show(self.notebook, show, True)
        self.SetAutoLayout(True)
        self.SetSizerAndFit(self.sizer, True)
        self.sizer.SetSizeHints(self)
        self.Layout()
        self.menu.Check(wx.ID_VIEW_DETAILS, show)
        self.disclose.SetToggle(self.show_info)

    def OnDetails(self, evt):
        self.ApplyLayout(not self.show_info)

    def OnCopy(self, evt):
        dobj = wx.TextDataObject()
        dobj.SetText(repr(ELEMENTS[self.selected + 1]))
        if wx.TheClipboard.Open():
            wx.TheClipboard.SetData(dobj)
            wx.TheClipboard.Close()

    def OnAbout(self, evt):
        import wx.adv

        info = wx.adv.AboutDialogInfo()
        if os.path.exists(MainApp.icon):
            info.SetIcon(wx.Icon(MainApp.icon, wx.BITMAP_TYPE_PNG))
        info.SetName(MainApp.name)
        info.SetVersion(MainApp.version)
        info.SetCopyright(MainApp.copyright)
        info.SetWebSite(MainApp.website)
        wx.adv.AboutBox(info)

    def OnWebsite(self, evt):
        webbrowser.open(MainApp.website)

    def OnWikipedia(self, evt):
        ele = ELEMENTS[self.selected + 1].name
        webbrowser.open(f'https://en.wikipedia.org/wiki/{ele}', 1)

    def OnWebElements(self, evt):
        ele = ELEMENTS[self.selected + 1].name.lower()
        webbrowser.open(f'https://www.webelements.com/{ele}/', 1)

    def OnSelect(self, evt):
        self.SetSelection(evt.GetSelection())

    def SetSelection(self, select):
        """Set active element."""
        if self.selected != select:
            self.selected = select
            self.description.SetSelection(select)
            self.table.SetSelection(select)
            self.details.SetSelection(select)

    def OnExit(self, evt):
        self.Close()


class PeriodicPanel(wx.Panel):
    """Periodic table of elements panel."""

    LAYOUT = """
        .  1  .  .  .  .  .  .  .  .  .  .  .  .  .  .  .  .  18 .
        1  H  2  .  .  .  .  .  .  .  .  .  .  13 14 15 16 17 He .
        2  Li Be .  .  .  .  .  .  .  .  .  .  B  C  N  O  F  Ne .
        3  Na Mg 3  4  5  6  7  8  9  10 11 12 Al Si P  S  Cl Ar .
        4  K  Ca Sc Ti V  Cr Mn Fe Co Ni Cu Zn Ga Ge As Se Br Kr .
        5  Rb Sr Y  Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I  Xe .
        6  Cs Ba *  Hf Ta W  Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn .
        7  Fr Ra ** Rf Db Sg Bh Hs Mt .  .  .  .  .  .  .  .  .  .
        .  .  .  .  .  .  .  .  .  .  .  .  .  .  .  .  .  .  .  .
        .  .  .  *  La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu .
        .  .  .  ** Ac Th Pa U  Np Pu Am Cm Bk Cf Es Fm Md No Lr .
    """

    def __init__(self, *args, **kwds):
        kwds['style'] = wx.TAB_TRAVERSAL
        wx.Panel.__init__(self, *args, **kwds)
        rows = len(PeriodicPanel.LAYOUT.splitlines()) - 2
        cols = len(PeriodicPanel.LAYOUT.splitlines()[1].split())
        self.sizer = wx.FlexGridSizer(rows, cols, 0, 0)
        self.buttons: list[ElementButton | int] = list(range(len(ELEMENTS)))
        self.selected = -1
        self.info = ElementPanel(self, -1, pos=(0, 0))
        spacer = self.FromDIP(SPACER)

        # create element buttons
        width: int
        height: int
        width, height = self.info.Size
        buttonsize = max(
            math.ceil((width + 4) / 9.0),
            # info panel must fit above the group labels in row 3
            math.ceil((height - spacer) / 2.5),
            self.FromDIP(30),
        )
        for row in PeriodicPanel.LAYOUT.splitlines()[1:-1]:
            for col in row.split():
                if col == '.':
                    self.sizer.Add((spacer, spacer))
                elif col[0] in '123456789*':
                    static = wx.StaticText(
                        self, -1, col, style=wx.ALIGN_CENTER | wx.ALIGN_BOTTOM
                    )
                    self.sizer.Add(
                        static,
                        0,
                        wx.ALL
                        | wx.ALIGN_CENTER_HORIZONTAL
                        | wx.ALIGN_CENTER_VERTICAL
                        | wx.FIXED_MINSIZE,
                        spacer // 2,
                    )
                else:
                    ele = ELEMENTS[col]
                    button = ElementButton(
                        self,
                        ele.number + 100,
                        ele.symbol,
                        size=(buttonsize, buttonsize),
                    )
                    self.buttons[ele.number - 1] = button
                    button.SetBezelWidth(1)
                    button.SetToolTip(ele.name)
                    c = COLORS[ele.series]
                    button.SetButtonColour(wx.Colour(c[0], c[1], c[2]))
                    self.sizer.Add(
                        button,
                        0,
                        wx.LEFT
                        | wx.BOTTOM
                        | wx.FIXED_MINSIZE
                        | wx.ALIGN_CENTER_HORIZONTAL
                        | wx.ALIGN_CENTER_VERTICAL,
                        0,
                    )
                    self.Bind(wx.EVT_BUTTON, self.OnSelect, button)

        self.SetAutoLayout(True)
        self.SetSizer(self.sizer)
        self.sizer.SetSizeHints(self)
        self.sizer.Fit(self)

        # position element info panel
        cw = self.sizer.GetColWidths()
        rh = self.sizer.GetRowHeights()
        self.info.Move((sum(cw[:3]) + cw[3] // 2, (rh[0] - spacer) // 2 - 1))

        # legend of chemical series
        self.legendpos = (sum(cw[:13]), (rh[0] - spacer) // 2 - 1)
        self.legendsize = (sum(cw[13:17]) + cw[17] // 2, -1)
        self.legend = stattext.GenStaticText(
            self,
            -1,
            ' Alkaline earth metals ',
            style=wx.ALIGN_CENTER,
            pos=self.legendpos,
            size=self.legendsize,
        )
        self.legend.SetForegroundColour(wx.BLACK)
        self.legend.SetToolTip('Chemical series')

        # blinking element button
        self.highlight = False
        self.timer = wx.Timer(self)
        self.timer.Start(750)
        self.Bind(wx.EVT_TIMER, self.OnTimer)

    def AddCtrl(self, ctrl, pos=200):
        self.sizer.Remove(pos)
        self.sizer.Insert(
            pos,
            ctrl,
            0,
            wx.ALL
            | wx.ALIGN_CENTER_HORIZONTAL
            | wx.ALIGN_BOTTOM
            | wx.FIXED_MINSIZE,
            0,
        )
        self.Layout()

    def OnTimer(self, evt):
        if self.selected < 0:
            return
        button = self.buttons[self.selected]
        assert isinstance(button, ElementButton)
        button.SetToggle(button.up)

    def OnSelect(self, evt):
        self.GetParent().SetSelection(evt.GetId() - 101)

    def SetSelection(self, select):
        """Set active element."""
        if self.selected == select:
            return
        # reset old selection
        if self.selected >= 0:
            button = self.buttons[self.selected]
            assert isinstance(button, ElementButton)
            button.SetToggle(False)
        # highlight new selection
        self.selected = select
        self.buttons[select].SetToggle(True)
        ele = ELEMENTS[select + 1]
        col = COLORS[ele.series]
        self.legend.SetBackgroundColour(wx.Colour(col[0], col[1], col[2]))
        self.legend.SetLabel(SERIES[ele.series])
        self.legend.Move(self.legendpos)
        self.legend.SetSize(self.legendsize)
        self.info.SetSelection(select)


class ElementPanel(wx.Panel):
    """Element information panel."""

    def __init__(self, *args, **kwds):
        kwds['style'] = wx.NO_BORDER | wx.TAB_TRAVERSAL
        wx.Panel.__init__(self, *args, **kwds)
        self.selected = -1

        # create controls
        self.number = wx.StaticText(self, -1, '808', style=wx.ALIGN_RIGHT)
        self.position = wx.StaticText(
            self, -1, '6, 88, 9', style=wx.ALIGN_LEFT
        )
        self.symbol = stattext.GenStaticText(
            self,
            -1,
            'Mm',
            style=wx.ALIGN_CENTER_HORIZONTAL | wx.ST_NO_AUTORESIZE,
        )
        self.symbol.SetForegroundColour(wx.BLACK)
        self.name = wx.StaticText(
            self, -1, 'Praseodymium ', style=wx.ALIGN_CENTER_HORIZONTAL
        )
        self.mass = wx.StaticText(
            self, -1, '123.4567890 ', style=wx.ALIGN_CENTER_HORIZONTAL
        )
        self.massnumber = wx.StaticText(
            self, -1, '123 A ', style=wx.ALIGN_RIGHT
        )
        self.protons = wx.StaticText(self, -1, '123 P ', style=wx.ALIGN_RIGHT)
        self.neutrons = wx.StaticText(self, -1, '123 N ', style=wx.ALIGN_RIGHT)
        self.electrons = wx.StaticText(
            self, -1, '123 e ', style=wx.ALIGN_RIGHT
        )
        self.eleshell = wx.StaticText(
            self, -1, '2, 8, 18, 32, 32, 15, 2', style=wx.ALIGN_LEFT
        )
        self.eleconfig = wx.StaticText(
            self,
            -1,
            '[Xe] 4f\u00b9\u2074 5d\u00b9\u2070 6s\u00b2 6p\u2076 ',
            style=wx.ALIGN_LEFT,
        )
        self.oxistates = wx.StaticText(self, -1, '1*, 2, 3, 4, 5, 6, -7 ')
        self.atmrad = wx.StaticText(self, -1, '1.234 A ', style=wx.ALIGN_RIGHT)
        self.ionpot = wx.StaticText(self, -1, '123.4567890 eV ')
        self.eleneg = wx.StaticText(self, -1, '123.45678 ')

        # set control properties
        font = self.GetFont()
        font.SetWeight(wx.FONTWEIGHT_BOLD)
        self.number.SetFont(font)
        self.name.SetFont(font)
        font.SetPointSize(int(font.GetPointSize() * 1.9))
        self.symbol.SetFont(font)
        self.symbol.SetMinSize(self.symbol.GetTextExtent(' Mm '))

        self.number.SetToolTip('Atomic number')
        self.position.SetToolTip('Group, Period, Block')
        self.symbol.SetToolTip('Symbol')
        self.name.SetToolTip('Name')
        self.mass.SetToolTip('Relative atomic mass')
        self.eleshell.SetToolTip('Electrons per shell')
        self.massnumber.SetToolTip('Mass number (most abundant isotope)')
        self.protons.SetToolTip('Protons')
        self.neutrons.SetToolTip('Neutrons (most abundant isotope)')
        self.electrons.SetToolTip('Electrons')
        self.eleconfig.SetToolTip('Electron configuration')
        self.oxistates.SetToolTip('Oxidation states')
        self.atmrad.SetToolTip('Atomic radius')
        self.ionpot.SetToolTip('Ionization potentials')
        self.eleneg.SetToolTip('Electronegativity')

        # layout
        spacer = self.FromDIP(SPACER)
        sizer = wx.GridBagSizer(0, 0)
        sizer.SetEmptyCellSize((spacer, spacer))
        fixed = wx.FIXED_MINSIZE
        sizer.Add(self.number, (0, 0), flag=wx.ALIGN_CENTER_HORIZONTAL | fixed)
        sizer.Add(
            self.position,
            (0, 1),
            flag=wx.ALIGN_LEFT | wx.LEFT | fixed,
            border=spacer // 2,
        )
        sizer.Add(self.symbol, (1, 0), (2, 2), flag=wx.ALIGN_CENTER)
        sizer.Add(
            self.name, (3, 0), (1, 2), flag=wx.ALIGN_CENTER_HORIZONTAL | fixed
        )
        sizer.Add(
            self.mass, (4, 0), (1, 2), flag=wx.ALIGN_CENTER_HORIZONTAL | fixed
        )
        sizer.Add(self.massnumber, (0, 2), flag=wx.ALIGN_RIGHT | fixed)
        sizer.Add(self.protons, (1, 2), flag=wx.ALIGN_RIGHT | fixed)
        sizer.Add(self.neutrons, (2, 2), flag=wx.ALIGN_RIGHT | fixed)
        sizer.Add(self.electrons, (3, 2), flag=wx.ALIGN_RIGHT | fixed)
        sizer.Add(self.atmrad, (4, 2), flag=wx.ALIGN_RIGHT | fixed)
        sizer.Add(self.eleconfig, (0, 4))
        sizer.Add(self.eleshell, (1, 4))
        sizer.Add(self.oxistates, (2, 4))
        sizer.Add(self.ionpot, (3, 4))
        sizer.Add(self.eleneg, (4, 4))
        self.SetAutoLayout(True)
        self.SetSizer(sizer)
        sizer.Fit(self)
        sizer.SetSizeHints(self)
        self.Layout()

    def SetSelection(self, select):
        """Set active element."""
        if self.selected == select:
            return
        self.Freeze()
        self.selected = select
        ele = ELEMENTS[select + 1]

        self.number.SetLabel(f'{ele.number}')
        self.position.SetLabel(f'{ele.group}, {ele.period}, {ele.block}')
        self.mass.SetLabel(f'{ele.mass:.10g}')
        self.eleshell.SetLabel(', '.join(f'{i}' for i in ele.eleshells))
        self.massnumber.SetLabel(f'{ele.nominalmass} A ')
        self.protons.SetLabel(f'{ele.protons} P ')
        self.neutrons.SetLabel(f'{ele.neutrons} N ')
        self.electrons.SetLabel(f'{ele.electrons} e ')
        self.oxistates.SetLabel(ele.oxistates)
        self.atmrad.SetLabel(f'{ele.atmrad:.10g} \xc5 ' if ele.atmrad else '')
        self.eleneg.SetLabel(f'{ele.eleneg:.10g} ' if ele.eleneg else '')
        self.ionpot.SetLabel(
            f'{ele.ionenergy[0]:.10g} eV' if ele.ionenergy else ''
        )
        col = COLORS[ele.series]
        self.symbol.SetBackgroundColour(wx.Colour(col[0], col[1], col[2]))
        self.symbol.SetLabel(ele.symbol)
        self.symbol.Refresh()
        self.name.SetLabel(ele.name)

        label = []
        for orb in ele.eleconfig.split():
            if orb.startswith('[') and len(orb) > 2:
                label.append(orb)
            else:
                label.append(orb[:2] + orb[2:].translate(SUPERSCRIPT))
        self.eleconfig.SetLabel(' '.join(label))

        self.Thaw()
        self.Layout()


class DetailsPanel(wx.Panel):
    """Element details panel."""

    def __init__(self, *args, **kwds):
        kwds['style'] = wx.NO_BORDER | wx.TAB_TRAVERSAL
        wx.Panel.__init__(self, *args, **kwds)
        self.selected = -1

        # create controls
        self.names = LabeledCtrl(
            self,
            wx.ComboBox,
            'Element Name',
            choices=[p.name for p in ELEMENTS],
            style=wx.CB_READONLY | wx.CB_SORT,
            size=(1, -1),
        )
        self.symbols = LabeledCtrl(
            self,
            wx.ComboBox,
            'Symbol',
            '',
            choices=[p.symbol for p in ELEMENTS],
            style=wx.CB_READONLY | wx.CB_SORT,
            size=(1, -1),
        )
        self.numbers = LabeledCtrl(
            self,
            wx.ComboBox,
            'Number',
            choices=[f'{p.number}' for p in ELEMENTS],
            style=wx.CB_READONLY,
            size=(1, -1),
        )
        self.mass = LabeledCtrl(
            self,
            wx.ComboBox,
            'Relative Atomic Mass',
            choices=[
                (
                    f'{p.mass:.10g} \xb1 {p.mass_uncertainty:.2g}'
                    if p.mass_uncertainty
                    else f'{p.mass:.10g}'
                )
                for p in ELEMENTS
            ],
            style=wx.CB_READONLY,
            size=(1, -1),
        )
        self.atmrad = LabeledCtrl(
            self,
            wx.ComboBox,
            'Atomic Radius (\xc5)',
            choices=[f'{p.atmrad:.10g}' if p.atmrad else '' for p in ELEMENTS],
            style=wx.CB_READONLY,
            size=(1, -1),
        )
        self.covrad = LabeledCtrl(
            self,
            wx.ComboBox,
            'Covalent Radius (\xc5)',
            choices=[f'{p.covrad:.10g}' if p.covrad else '' for p in ELEMENTS],
            style=wx.CB_READONLY,
            size=(1, -1),
        )
        self.vdwrad = LabeledCtrl(
            self,
            wx.ComboBox,
            'V.d.Waals Radius (\xc5)',
            choices=[f'{p.vdwrad:.10g}' if p.vdwrad else '' for p in ELEMENTS],
            style=wx.CB_READONLY,
            size=(1, -1),
        )
        self.eleneg = LabeledCtrl(
            self,
            wx.ComboBox,
            'Electronegativity',
            choices=[f'{p.eleneg:.10g}' if p.eleneg else '' for p in ELEMENTS],
            style=wx.CB_READONLY,
            size=(1, -1),
        )
        self.eleconfig = LabeledCtrl(
            self,
            wx.ComboBox,
            'e- Config',
            choices=[p.eleconfig for p in ELEMENTS],
            style=wx.CB_READONLY,
            size=(1, -1),
        )
        self.eleshells = LabeledCtrl(
            self,
            wx.ComboBox,
            'Electrons per Shell',
            choices=[', '.join(f'{i}' for i in p.eleshells) for p in ELEMENTS],
            style=wx.CB_READONLY,
            size=(1, -1),
        )
        self.oxistates = LabeledCtrl(
            self,
            wx.ComboBox,
            'Oxidation States',
            choices=[p.oxistates for p in ELEMENTS],
            style=wx.CB_READONLY,
            size=(1, -1),
        )
        self.ionpot = LabeledCtrl(
            self,
            wx.Choice,
            'Ionization Potentials (eV)',
            choices=[],
            size=(1, -1),
        )
        self.isotopes = LabeledCtrl(
            self, wx.Choice, 'Isotopes', choices=[], size=(1, -1)
        )

        # layout
        spacer = self.FromDIP(SPACER)
        sizer = wx.BoxSizer(wx.VERTICAL)
        sizer_top = wx.BoxSizer(wx.HORIZONTAL)
        sizer_left = wx.BoxSizer(wx.VERTICAL)
        sizer_right = wx.BoxSizer(wx.VERTICAL)
        sizer_num = wx.BoxSizer(wx.HORIZONTAL)
        style = wx.RIGHT | wx.BOTTOM | wx.EXPAND | wx.ADJUST_MINSIZE
        sizer_left.Add(self.names, 0, style, spacer)
        sizer_left.Add(self.mass, 0, style, spacer)
        sizer_left.Add(self.atmrad, 0, style, spacer)
        sizer_left.Add(self.covrad, 0, style, spacer)
        sizer_left.Add(self.vdwrad, 0, style, spacer)
        sizer_left.Add(self.eleneg, 0, style, spacer)
        sizer_top.Add(sizer_left, 1, wx.LEFT | wx.RIGHT, 0)
        style = wx.BOTTOM | wx.EXPAND | wx.ADJUST_MINSIZE
        sizer_num.Add(self.symbols, 1, style, 0)
        sizer_num.Add((spacer, 5), 0, 0, 0)
        sizer_num.Add(self.numbers, 1, style, 0)
        sizer_right.Add(sizer_num, 0, style, spacer)
        sizer_right.Add(self.eleconfig, 0, style, spacer)
        sizer_right.Add(self.eleshells, 0, style, spacer)
        sizer_right.Add(self.oxistates, 0, style, spacer)
        sizer_right.Add(self.ionpot, 0, style, spacer)
        sizer_right.Add(self.isotopes, 0, style, spacer)
        sizer_top.Add(sizer_right, 1, wx.TOP | wx.RIGHT, 0)
        sizer.Add(
            sizer_top,
            1,
            wx.LEFT | wx.RIGHT | wx.TOP | wx.EXPAND | wx.ADJUST_MINSIZE,
            spacer,
        )
        self.SetAutoLayout(True)
        self.SetSizerAndFit(sizer, True)
        sizer.SetSizeHints(self)
        self.Layout()

        # bind events
        self.Bind(wx.EVT_COMBOBOX, self.OnSelectName, self.names.ctrl)
        self.Bind(wx.EVT_COMBOBOX, self.OnSelectSymbol, self.symbols.ctrl)
        self.Bind(wx.EVT_COMBOBOX, self.OnSelect, self.numbers.ctrl)
        self.Bind(wx.EVT_COMBOBOX, self.OnSelect, self.mass.ctrl)
        self.Bind(wx.EVT_COMBOBOX, self.OnSelect, self.atmrad.ctrl)
        self.Bind(wx.EVT_COMBOBOX, self.OnSelect, self.covrad.ctrl)
        self.Bind(wx.EVT_COMBOBOX, self.OnSelect, self.vdwrad.ctrl)
        self.Bind(wx.EVT_COMBOBOX, self.OnSelect, self.eleshells.ctrl)
        self.Bind(wx.EVT_COMBOBOX, self.OnSelect, self.eleneg.ctrl)
        self.Bind(wx.EVT_COMBOBOX, self.OnSelect, self.eleconfig.ctrl)
        self.Bind(wx.EVT_COMBOBOX, self.OnSelect, self.oxistates.ctrl)

    def SetSelection(self, select):
        """Set active element."""
        if self.selected == select:
            return
        self.selected = select
        ele = ELEMENTS[select + 1]

        self.names.ctrl.SetStringSelection(ele.name)
        self.symbols.ctrl.SetStringSelection(ele.symbol)
        self.numbers.ctrl.SetSelection(select)
        self.mass.ctrl.SetSelection(select)
        self.eleconfig.ctrl.SetSelection(select)
        self.atmrad.ctrl.SetSelection(select)
        self.covrad.ctrl.SetSelection(select)
        self.vdwrad.ctrl.SetSelection(select)
        self.eleneg.ctrl.SetSelection(select)
        self.eleshells.ctrl.SetSelection(select)
        self.oxistates.ctrl.SetSelection(select)

        self.isotopes.ctrl.Clear()
        for index, massnum in enumerate(sorted(ele.isotopes)):
            iso = ele.isotopes[massnum]
            self.isotopes.ctrl.Append(
                f'{massnum:3}:  '
                f'{iso.mass:8.4f} , '
                f'{iso.abundance * 100.0:8.4f}%'
            )
            if massnum == ele.nominalmass:
                self.isotopes.ctrl.SetSelection(index)

        self.ionpot.ctrl.Clear()
        for ion in ele.ionenergy:
            self.ionpot.ctrl.Append(f'{ion:8.4f}')
        if ele.ionenergy:
            self.ionpot.ctrl.SetSelection(0)

    def OnSelect(self, evt):
        self.SetSelection(evt.GetSelection())
        event = SelectionEvent(
            PTE_EVT_ELE_CHANGED, self.GetId(), self.selected
        )
        self.GetEventHandler().ProcessEvent(event)
        evt.Skip()

    def OnSelectName(self, evt):
        self.SetSelection(ELEMENTS[evt.GetString()].number - 1)
        event = SelectionEvent(
            PTE_EVT_ELE_CHANGED, self.GetId(), self.selected
        )
        self.GetEventHandler().ProcessEvent(event)
        evt.Skip()

    def OnSelectSymbol(self, evt):
        self.SetSelection(ELEMENTS[evt.GetString()].number - 1)
        event = SelectionEvent(
            PTE_EVT_ELE_CHANGED, self.GetId(), self.selected
        )
        self.GetEventHandler().ProcessEvent(event)
        evt.Skip()


class DescriptionPanel(wx.Panel):
    """Element description panel."""

    def __init__(self, *args, **kwds):
        kwds['style'] = wx.NO_BORDER | wx.TAB_TRAVERSAL
        wx.Panel.__init__(self, *args, **kwds)
        self.selected = -1

        self.description = wx.TextCtrl(
            self, -1, ' \n \n', style=wx.TE_MULTILINE | wx.TE_READONLY
        )
        font = self.description.GetFont()
        font.SetPointSize(font.GetPointSize() + 1)
        self.description.SetFont(font)
        sizer = wx.BoxSizer(wx.VERTICAL)
        sizer.Add(
            self.description,
            1,
            wx.TOP
            | wx.LEFT
            | wx.RIGHT
            | wx.BOTTOM
            | wx.EXPAND
            | wx.FIXED_MINSIZE,
            self.FromDIP(SPACER),
        )

        self.SetAutoLayout(True)
        self.SetSizerAndFit(sizer, True)
        sizer.SetSizeHints(self)
        self.Layout()

    def SetSelection(self, select):
        """Set active element."""
        if self.selected == select:
            return
        self.selected = select

        ele = ELEMENTS[select + 1]
        self.description.SetValue(ele.description)


class ElementButton(buttons.GenToggleButton):
    """Button representing chemical element."""

    def __init__(self, *args, **kwds):
        buttons.GenToggleButton.__init__(self, *args, **kwds)
        self.color = wx.Colour(255, 255, 255)
        self.Bind(wx.EVT_ERASE_BACKGROUND, self.OnEraseBackground)

    def OnEraseBackground(self, evt):
        pass

    def SetButtonColour(self, color):
        self.color = color

    def OnPaint(self, evt):
        width: int
        height: int
        width, height = self.GetClientSize()
        dc = wx.BufferedPaintDC(self)
        brush = wx.Brush(self.GetBackgroundColour(), wx.BRUSHSTYLE_SOLID)
        if wx.Platform == '__WXMAC__':
            brush.MacSetTheme(1)  # kThemeBrushDialogBackgroundActive
        dc.SetBackground(brush)
        dc.SetPen(wx.TRANSPARENT_PEN)
        dc.SetBrush(
            wx.Brush(self.color if self.up else 'WHITE', wx.BRUSHSTYLE_SOLID)
        )
        dc.Clear()
        dc.DrawRectangle((1, 1), (width - 2, height - 2))
        if self.up:
            self.DrawBezel(dc, 0, 0, width - 1, height - 1)
        self.DrawLabel(dc, width, height)
        if self.hasFocus and self.useFocusInd:
            self.DrawFocusIndicator(dc, width, height)

    def DrawLabel(self, dc, width, height, dx=0, dy=0):
        font = self.GetFont()
        font.SetWeight(wx.FONTWEIGHT_BOLD)
        dc.SetFont(font)

        if self.IsEnabled():
            dc.SetTextForeground(self.GetForegroundColour())
        else:
            dc.SetTextForeground(
                wx.SystemSettings.GetColour(wx.SYS_COLOUR_GRAYTEXT)
            )

        label = self.GetLabel()
        txtwidth, txtheight = dc.GetTextExtent(label)
        xpos = (width - txtwidth) // 2
        ypos = ((height * 3) // 4 - txtheight) // 2 - self.FromDIP(1)
        dc.DrawText(label, xpos, ypos)

        font.SetWeight(wx.FONTWEIGHT_LIGHT)
        font.SetPointSize((font.GetPointSize() * 6) // 8)
        dc.SetFont(font)
        label = f'{self.GetId() - 100}'
        txtwidth, txtheight = dc.GetTextExtent(label)
        dc.DrawText(
            label,
            (width - txtwidth) // 2,
            self.FromDIP(4) + ypos + (height - txtheight) // 2,
        )


class LabeledCtrl(wx.BoxSizer):
    """BoxSizer containing label, control, and unit."""

    unit: wx.StaticText | None

    def __init__(self, parent, control, label, unit=None, space='  ', **kwds):
        wx.BoxSizer.__init__(self, wx.HORIZONTAL)
        self.label = wx.StaticText(parent, -1, label + space)
        self.ctrl = control(parent, -1, **kwds)
        self.Add(self.label, 0, wx.ALIGN_CENTER_VERTICAL | wx.FIXED_MINSIZE)
        self.Add(
            self.ctrl,
            1,
            wx.LEFT | wx.EXPAND | wx.ADJUST_MINSIZE,
            # | wx.ALIGN_CENTER_VERTICAL | wx.ALIGN_RIGHT
            0,
        )
        if unit:
            self.unit = wx.StaticText(parent, -1, unit)
            self.Add(
                self.unit,
                0,
                wx.RIGHT | wx.ALIGN_CENTER_VERTICAL | wx.FIXED_MINSIZE,
                0,
            )
        else:
            self.unit = None


class DisclosureCtrl(buttons.GenToggleButton):
    """Disclosure triangle button."""

    def __init__(self, parent, winid, label, *args, **kwds):
        kwds['style'] = wx.BORDER_NONE | wx.BU_EXACTFIT
        buttons.GenToggleButton.__init__(
            self, parent, winid, label, *args, **kwds
        )
        self.SetInitialSize(self.DoGetBestSize())
        self.labelDelta = 0
        self.useFocusInd = False
        self.SetToolTip('Show')
        self.Bind(wx.EVT_ERASE_BACKGROUND, self.OnEraseBackground)

    def OnEraseBackground(self, evt):
        pass

    def Notify(self):
        buttons.GenToggleButton.Notify(self)
        self.SetToolTip('Show' if self.up else 'Hide')

    def DoGetBestSize(self):
        width: int
        height: int
        size = self.FromDIP(13)
        label = self.GetLabel()
        if not label:
            return wx.Size(size, size)
        width, height = self.GetTextExtent(label)
        return wx.Size(
            size + self.FromDIP(5) + width,
            max(size, height) + self.FromDIP(4),
        )

    def OnPaint(self, evt):
        width: int
        height: int
        width, height = self.GetClientSize()
        dc = wx.BufferedPaintDC(self)
        dc.SetBackground(
            wx.Brush(self.GetBackgroundColour(), wx.BRUSHSTYLE_SOLID)
        )
        dc.Clear()
        self.DrawLabel(dc, width, height)

    def DrawLabel(self, dc, width, height, dx=0, dy=0):
        if self.IsEnabled():
            # dark gray in light mode, light gray in dark mode
            fg = self.GetForegroundColour()
            bg = self.GetBackgroundColour()
            color = wx.Colour(
                *(
                    round(f * 0.6 + b * 0.4)
                    for f, b in zip(fg.Get(False), bg.Get(False), strict=True)
                )
            )
        else:
            color = wx.SystemSettings.GetColour(wx.SYS_COLOUR_GRAYTEXT)
        size = self.FromDIP(13)
        top = (height - size) / 2
        lo = size * 0.15
        hi = size * 0.85
        if self.up:
            # collapsed: pointing right
            points = [(lo, top + lo), (hi, top + size / 2), (lo, top + hi)]
        else:
            points = [(lo, top + lo), (hi, top + lo), (size / 2, top + hi)]
        gc = wx.GraphicsContext.Create(dc)
        gc.SetPen(wx.TRANSPARENT_PEN)
        gc.SetBrush(wx.Brush(color, wx.BRUSHSTYLE_SOLID))
        path = gc.CreatePath()
        path.MoveToPoint(*points[0])
        for point in points[1:]:
            path.AddLineToPoint(*point)
        path.CloseSubpath()
        gc.FillPath(path)
        del gc

        label = self.GetLabel()
        if label:
            dc.SetFont(self.GetFont())
            dc.SetTextForeground(color)
            _txtwidth, txtheight = dc.GetTextExtent(label)
            dc.DrawText(
                label,
                size + self.FromDIP(5),
                (height - txtheight) // 2,
            )


class SelectionEvent(wx.PyCommandEvent):
    """Notification of changed element."""

    def __init__(self, evtType, winid, sel):
        wx.PyCommandEvent.__init__(self, evtType, winid)
        self.selection = sel

    def GetSelection(self):
        return self.selection


PTE_EVT_ELE_CHANGED = wx.NewEventType()
EVT_ELE_CHANGED: wx.PyEventBinder[SelectionEvent] = wx.PyEventBinder(
    PTE_EVT_ELE_CHANGED, 1
)

SPACER = 12 if wx.Platform == '__WXMAC__' else 10
BORDER = 22 if wx.Platform == '__WXMAC__' else 10

SUPERSCRIPT = str.maketrans(
    '0123456789',
    '\u2070\u00b9\u00b2\u00b3\u2074\u2075\u2076\u2077\u2078\u2079',
)

COLORS = {
    1: (0x99, 0xFF, 0x99),  # Nonmetals
    2: (0xC0, 0xFF, 0xFF),  # Noble gases
    3: (0xFF, 0x99, 0x99),  # Alkali metals
    4: (0xFF, 0xDE, 0xAD),  # Alkaline earth metals
    5: (0xCC, 0xCC, 0x99),  # Metalloids
    6: (0xFF, 0xFF, 0x99),  # Halogens
    7: (0xCC, 0xCC, 0xCC),  # Poor metals
    8: (0xFF, 0xC0, 0xC0),  # Transition metals
    9: (0xFF, 0xBF, 0xFF),  # Lanthanides
    10: (0xFF, 0x99, 0xCC),  # Actinides
}


def main():
    """Run the application."""
    if wx.Platform == '__WXMSW__':
        # avoid blurry bitmap-scaled rendering on high-DPI displays
        import contextlib
        import ctypes

        try:
            # per-monitor v2
            ctypes.windll.user32.SetProcessDpiAwarenessContext(
                ctypes.c_void_p(-4)
            )
        except (AttributeError, OSError):
            with contextlib.suppress(AttributeError, OSError):
                ctypes.windll.shcore.SetProcessDpiAwareness(2)
    MainApp(0).MainLoop()


if __name__ == '__main__':
    main()

# mypy: allow-untyped-defs, allow-untyped-calls
# mypy: disable-error-code="misc, attr-defined, no-redef"
