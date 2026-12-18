#include <clocale>
#include <iostream>

#include "graph.hpp"
#include "parameter.hpp"
#include "random.hpp"

#if defined(QTGRAPHICS) || defined(QTGLGRAPHICS)
#include <QtGlobal>
#endif

void start_graphics(int argc, char **argv) {
  extern Parameter par;
  int window_size_x = par.domain.sizex * 2;
  int window_size_y = par.domain.sizey * 2;

#if defined(QTGRAPHICS) || defined(QTGLGRAPHICS)
  // Select a headless Qt platform automatically for non-graphical runs,
  // while respecting an explicit user choice.
  if (!par.run.graphics && !qEnvironmentVariableIsSet("QT_QPA_PLATFORM"))
    qputenv("QT_QPA_PLATFORM", "minimal");
#endif

#ifdef QTGRAPHICS
  QApplication a(argc, argv);
  // Qt loads the system locale, but simulation files use decimal points.
  std::setlocale(LC_NUMERIC, "C");
  QtGraphics g(window_size_x, window_size_y);
  a.connect(&g, SIGNAL(SimulationDone(void)), SLOT(quit(void)));
  g.show();
  a.exec();
#endif

  #ifdef GLGRAPHICS
    extern GLGraphics *graphics_object;
    glutInit(&argc, argv);
    graphics_object = new GLGraphics(window_size_x, window_size_y);
    glutMainLoop();
  #endif

  #ifdef QTGLGRAPHICS
    QGuiApplication app(argc, argv);
    std::setlocale(LC_NUMERIC, "C");
    QtGLGraphics graphics(window_size_x, window_size_y);
    graphics.show();
    app.exec();
  #endif

  #ifdef X11GRAPHICS
    X11Graphics g(window_size_x, window_size_y);
    int t;
    for (t = 0; t < par.run.mcs; t++) {
      g.TimeStep();
    }
  #endif
  
}
