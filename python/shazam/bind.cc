#include <nanobind/nanobind.h>
#include <nanobind/ndarray.h>
#include <nanobind/stl/chrono.h>
#include <nanobind/stl/string.h>
#include <nanobind/stl/vector.h>

#include <vector>

#include "shazam/frb.h"
#include "shazam/hdr.h"
#include "shazam/tel.h"

using namespace shazam;
namespace nb = nanobind;
using namespace nb::literals;

namespace {
  /** Hand a vector over to numpy as an (nt, nf) array, without copying it again. **/
  template <typename T> nb::ndarray<nb::numpy, T, nb::ndim<2>> toarray(std::vector<T>&& data,
                                                                        size_t nf) {
    auto* owned = new std::vector<T>(std::move(data));
    size_t nt = owned->size() / nf;
    nb::capsule owner(owned, [](void* p) noexcept { delete (std::vector<T>*)p; });
    return nb::ndarray<nb::numpy, T, nb::ndim<2>>(owned->data(), {nt, nf}, owner);
  }

  nb::dict todict(const HeaderInfo& x) {
    nb::dict d;
    d["nf"] = x.nf;
    d["fh"] = x.fh;
    d["fl"] = x.fl;
    d["df"] = x.df;
    d["bw"] = x.bw;
    d["dt"] = x.dt;
    d["ra"] = x.ra;
    d["dec"] = x.dec;
    d["nbits"] = x.nbits;
    d["beamid"] = x.beamid;
    d["hostid"] = x.hostid;
    d["nbeams"] = x.nbeams;
    d["source"] = x.source;
    d["nstokes"] = x.nstokes;
    d["flipped"] = x.flipped;
    d["beamras"] = x.beamras;
    d["beamdecs"] = x.beamdecs;
    d["hostname"] = x.hostname;
    d["beammode"] = x.beammode;
    d["observer"] = x.observer;
    d["antspol1"] = x.antspol1;
    d["antspol2"] = x.antspol2;
    d["gtaccode"] = x.gtaccode;
    d["gtactitle"] = x.gtactitle;
    d["antmaskpol1"] = x.antmaskpol1;
    d["antmaskpol2"] = x.antmaskpol2;
    d["npcbaselines"] = x.npcbaselines;
    d["nbeamspernode"] = x.nbeamspernode;
    return d;
  }

  /** Header and layout properties shared by both ring buffers. **/
  template <typename Ring> void addcommon(nb::class_<Ring>& cls) {
    cls.def_prop_ro("mode", [](Ring& x) { return x.mode() == READ ? "r" : "w"; })
        .def_prop_ro("opened", &Ring::opened)
        .def_prop_ro("issigned", &Ring::issigned)
        .def_prop_ro("header", [](Ring& x) { return todict(x.info()); })
        .def("update", &Ring::update)
        .def_prop_ro("nf", [](Ring& x) { return x.info().nf; })
        .def_prop_ro("fh", [](Ring& x) { return x.info().fh; })
        .def_prop_ro("fl", [](Ring& x) { return x.info().fl; })
        .def_prop_ro("df", [](Ring& x) { return x.info().df; })
        .def_prop_ro("bw", [](Ring& x) { return x.info().bw; })
        .def_prop_ro("dt", [](Ring& x) { return x.info().dt; })
        .def_prop_ro("nbits", [](Ring& x) { return x.nbits(); })
        .def_prop_ro("nstokes", [](Ring& x) { return x.info().nstokes; })
        .def_prop_ro("flipped", [](Ring& x) { return x.info().flipped; })
        .def_prop_ro("ra", [](Ring& x) { return x.info().ra; })
        .def_prop_ro("dec", [](Ring& x) { return x.info().dec; })
        .def_prop_ro("source", [](Ring& x) { return x.info().source; })
        .def_prop_ro("beammode", [](Ring& x) { return x.info().beammode; })
        .def_prop_ro("observer", [](Ring& x) { return x.info().observer; })
        .def_prop_ro("gtaccode", [](Ring& x) { return x.info().gtaccode; })
        .def_prop_ro("gtactitle", [](Ring& x) { return x.info().gtactitle; })
        .def_prop_ro("antmaskpol1", [](Ring& x) { return x.info().antmaskpol1; })
        .def_prop_ro("antmaskpol2", [](Ring& x) { return x.info().antmaskpol2; })
        .def_prop_ro("antspol1", [](Ring& x) { return x.info().antspol1; })
        .def_prop_ro("antspol2", [](Ring& x) { return x.info().antspol2; })
        .def_prop_ro("beamid", [](Ring& x) { return x.info().beamid; })
        .def_prop_ro("hostid", [](Ring& x) { return x.info().hostid; })
        .def_prop_ro("nbeams", [](Ring& x) { return x.info().nbeams; })
        .def_prop_ro("hostname", [](Ring& x) { return x.info().hostname; })
        .def_prop_ro("npcbaselines", [](Ring& x) { return x.info().npcbaselines; })
        .def_prop_ro("nbeamspernode", [](Ring& x) { return x.info().nbeamspernode; })
        .def_prop_ro("beamras", [](Ring& x) { return x.info().beamras; })
        .def_prop_ro("beamdecs", [](Ring& x) { return x.info().beamdecs; })
        .def_prop_ro("blksamps", [](Ring&) { return (long)Ring::blksamps(); })
        .def_prop_ro("blksize", &Ring::blksize)
        .def_prop_ro("blktime", &Ring::blktime)
        .def_prop_ro("curblk", &Ring::curblk)
        .def_prop_ro("currec", [](Ring& x) { return (long)x.currec(); })
        .def_prop_ro("timestamps", &Ring::timestamps);
  }
}  // namespace

NB_MODULE(core, m) {
  m.attr("TELHDRKEY") = TELHDRKEY;
  m.attr("TELBUFKEY") = TELBUFKEY;
  m.attr("FRBHDRKEY") = FRBHDRKEY;
  m.attr("FRBBUFKEY") = FRBBUFKEY;

  /** The TEL ring buffer: signed 8-bit data, read-only from Python. **/
  nb::class_<TELRing> tel(m, "TELRing");
  tel.def(nb::init<int, int>(), "hdrkey"_a = TELHDRKEY, "bufkey"_a = TELBUFKEY);
  addcommon(tel);
  tel.def_prop_ro("maxrecs", [](TELRing&) { return TELRing::maxrecs(); })
      .def_prop_ro("recsize", &TELRing::recsize)
      .def_prop_ro("acqover", &TELRing::acqover)
      .def_prop_ro("acqok", &TELRing::acqok)
      .def_prop_ro("gpsok", &TELRing::gpsok)
      .def_prop_ro("lastseq", &TELRing::lastseq)
      .def("findrec", &TELRing::findrec, "seq"_a)
      .def("marked", &TELRing::marked, "rec"_a)
      .def("dataok", &TELRing::dataok, "rec"_a)
      .def("unixtime", &TELRing::unixtime, "rec"_a)
      .def(
          "getrec",
          [](TELRing& x, int rec, int beam) {
            return toarray(x.getrec(rec, beam), (size_t)x.nf());
          },
          "rec"_a, "beam"_a)
      .def(
          "getblk",
          [](TELRing& x, int beam, unsigned seq) {
            return toarray(x.getblk(beam, seq), (size_t)x.nf());
          },
          "beam"_a, "seq"_a)
      .def(
          "getblks",
          [](TELRing& x, int beam, unsigned seq0, unsigned seqN) {
            return toarray(x.getblks(beam, seq0, seqN), (size_t)x.nf());
          },
          "beam"_a, "seq0"_a, "seqN"_a)
      .def(
          "getslice",
          [](TELRing& x, int beam, double tbeg, double tend) {
            return toarray(x.getslice(beam, tbeg, tend), (size_t)x.nf());
          },
          "beam"_a, "tbeg"_a, "tend"_a);

  /** The FRB ring buffer: unsigned 8-bit data, read-only from Python. **/
  nb::class_<FRBRing> frb(m, "FRBRing");
  frb.def(nb::init<int, int>(), "hdrkey"_a = FRBHDRKEY, "bufkey"_a = FRBBUFKEY);
  addcommon(frb);
  frb.def_prop_ro("maxblks", [](FRBRing&) { return FRBRing::maxblks(); })
      .def_prop_ro("subblks", [](FRBRing&) { return FRBRing::subblks(); })
      .def_prop_ro("size", &FRBRing::size)
      .def_prop_ro("empty", &FRBRing::empty)
      .def_prop_ro("status", &FRBRing::status)
      .def_prop_ro("active", &FRBRing::active)
      .def("available", &FRBRing::available, "seq"_a)
      .def("timeofblk", &FRBRing::timeofblk, "seq"_a)
      .def("unixtime", &FRBRing::unixtime, "slot"_a)
      .def(
          "getblk",
          [](FRBRing& x, int beam, unsigned seq) {
            return toarray(x.getblk(beam, seq), (size_t)x.nf());
          },
          "beam"_a, "seq"_a)
      .def(
          "getblks",
          [](FRBRing& x, int beam, unsigned seq0, unsigned seqN) {
            return toarray(x.getblks(beam, seq0, seqN), (size_t)x.nf());
          },
          "beam"_a, "seq0"_a, "seqN"_a)
      .def(
          "getslice",
          [](FRBRing& x, int beam, double tbeg, double tend) {
            return toarray(x.getslice(beam, tbeg, tend), (size_t)x.nf());
          },
          "beam"_a, "tbeg"_a, "tend"_a)
      .def(
          "getburst",
          [](FRBRing& x, int beam, double t0, double dm, double width) {
            return toarray(x.getburst(beam, t0, dm, width), (size_t)x.nf());
          },
          "beam"_a, "t0"_a, "dm"_a, "width"_a);
}
