#include "plotter.hpp"
#include "cell.hpp"
#include "dish.hpp"
#include "parameter.hpp"
#include <iostream>

#include "ca.hpp"
#include "pde.hpp"

Plotter::Plotter(Dish *dish_pointer, Graphics *graphics_pointer) {
  extern Parameter par;
  dish = dish_pointer;
  graphics = graphics_pointer;
#ifdef GLGRAPHICS
  glgraphics = (GLGraphics *)graphics;
#endif
#ifdef QTGLGRAPHICS
  glgraphics = (QtGLGraphics *)graphics;
#endif
  sigma_col = new int[par.domain.sizex * par.domain.sizey];
}

void Plotter::SetPDEDensityLayer(int layer) {
  if (layer < 0 || layer >= dish->PDEfield->Layers())
    throw "Plotter::SetPDEDensityLayer: PDE layer out of range.";
  pde_density_layer = layer;
}

void Plotter::SetPDEContourLayer(int layer) {
  if (layer < 0 || layer >= dish->PDEfield->Layers())
    throw "Plotter::SetPDEContourLayer: PDE layer out of range.";
  pde_contour_layer = layer;
}

#if defined(GLGRAPHICS) || defined(QTGLGRAPHICS)

void Plotter::plotPDEDensity() {
  glgraphics->DensityPlot(dish->PDEfield->getSigma()[pde_density_layer][0], par.domain.sizex, par.domain.sizey, 0, 0, 0.3);
}

void Plotter::plotCPMLines() {
  glgraphics->cpmLinePlot(dish->CPM->getSigma()[0], par.domain.sizex, par.domain.sizey, 0, 0, 0);
}

void Plotter::plotPDEContourLines() {
  glgraphics->contourPlot(dish->PDEfield->getSigma()[pde_contour_layer][0], par.domain.sizex,
                          par.domain.sizey, 0, 1.0, 0.0);
}

void Plotter::plotCPMCellTypes() {
  dish->CPM->fillCellColArr(sigma_col);
  glgraphics->intPlot(sigma_col, par.domain.sizex, par.domain.sizey);
}

#else

void Plotter::plotPDEDensity()
{
    for (int x = 0; x < par.domain.sizex; x++)
    {
        for (int y = 0; y < par.domain.sizey; y++)
        {
            dish->PDEfield->plotPos(x, y, graphics, 0);
        }
    }
}

void Plotter::plotCPMLines()
{
    for (int x = 0; x < par.domain.sizex; x++)
    {
        for (int y = 0; y < par.domain.sizey; y++)
        {
            dish->CPM->linePlotPos(x, y, graphics);
        }
    }
}

void Plotter::plotPDEContourLines()
{
    dish->PDEfield->ContourPlot(graphics, 0, 7);
}

void Plotter::plotCPMCellTypes()
{
    for (int x = 0; x < par.domain.sizex; x++)
    {
        for (int y = 0; y < par.domain.sizey; y++)
        {
            dish->CPM->plotPos(x, y, graphics);
        }
    }
}

void Plotter::plotActModel()
{
    for (int x = 0; x < par.domain.sizex; x++)
    {
        for (int y = 0; y < par.domain.sizey; y++)
        {
            double val = dish->CPM->act_field.Value({x, y});
            if (val > 0.0)
            graphics->Rectangle(
                (((int)((val / ((val) + 1.)) * 100)) % 100) + 155, x, y);
        }
    }
}

#endif
