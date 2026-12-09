AUTOMAKE_OPTIONS = foreign

AM_CXXFLAGS = `geant4-config --cflags`

AM_CPPFLAGS = \
  -I$(includedir) \
  -isystem$(OFFLINE_MAIN)/include \
  -isystem$(ROOTSYS)/include

AM_LDFLAGS = \
  -L$(libdir) \
  -L$(OFFLINE_MAIN)/lib

pkginclude_HEADERS = \
  PHG4ChimneyDetector.h \
  PHG4ChimneyDisplayAction.h \
  PHG4ChimneySubsystem.h

lib_LTLIBRARIES = \
  libg4chimney.la

libg4chimney_la_SOURCES = \
  PHG4ChimneyDetector.cc \
  PHG4ChimneyDisplayAction.cc \
  PHG4ChimneySubsystem.cc

libg4chimney_la_LIBADD = \
  -lg4detectors \
  -lphparameter \
  -lSubsysReco \
  -lphool

# leave generic name for test executable, they stay in the local build area
# this preserves a similar "look and feel"
BUILT_SOURCES = testexternals.cc

noinst_PROGRAMS = \
  testexternals

testexternals_SOURCES = testexternals.cc
testexternals_LDADD = libg4chimney.la

testexternals.cc:
	echo "//*** this is a generated file. Do not commit, do not edit" > $@
	echo "int main()" >> $@
	echo "{" >> $@
	echo "  return 0;" >> $@
	echo "}" >> $@

clean-local:
	rm -f $(BUILT_SOURCES)
