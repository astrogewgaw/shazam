#include "shazam/hdr.h"

#include <cstring>
#include <stdexcept>
#include <string>

namespace shazam {
  namespace {
    /** Read a fixed-size char array that may not be null-terminated. **/
    template <size_t N> std::string getstr(const char (&field)[N]) {
      return std::string(field, strnlen(field, N));
    }

    /** Write a string into a fixed-size char array, truncating and null-terminating it. **/
    template <size_t N> void putstr(char (&field)[N], const std::string& value) {
      std::memset(field, 0, N);
      std::memcpy(field, value.data(), std::min(value.size(), N - 1));
    }

    std::vector<std::string> antsfrommask(unsigned int mask) {
      std::vector<std::string> ants;
      for (int i = 0; i < NANTENNAS; ++i)
        if ((1u << i) & mask) ants.push_back(ANTENNAS[i]);
      return ants;
    }
  }  // namespace

  HeaderInfo parsehdr(const BeamHeaderType* hdr) {
    if (hdr == nullptr) throw std::runtime_error("NULL HEADER. ABORT.");
    HeaderInfo info;
    const ScanInfoType* scan = &(hdr->ScanTab[0]);
    const BeamGenType* gen = &(hdr->BeamGenHdr);

    /** Beam and host parameters. **/
    info.beamid = gen->BeamHostID;
    info.hostid = gen->BeamHostID;
    info.hostname = getstr(gen->BeamHostName);

    /** Data parameters. **/
    info.nbits = 8;
    info.nf = hdr->corr.corrpar.channels;
    info.fh = scan->source.freq[0] / 1e6;
    info.df = hdr->corr.corrpar.f_step / 1e6;
    info.flipped = scan->source.net_sign[0] == -1;
    info.dt = (hdr->corr.corrpar.clock != 0.0f)
                  ? hdr->corr.daspar.gsb_final_bw * gen->SampInterval / hdr->corr.corrpar.clock
                  : 0.0;
    info.bw = info.nf * info.df;
    /** With net_sign = -1, freq[0] is at the bottom of the band. flipband moves it up by the **/
    /** bandwidth (as Ares does), so fh must be freq[0] + bw here for the two to agree.      **/
    if (info.flipped) info.fh = info.fh + info.bw;
    info.fl = info.fh - info.bw + 0.5 * info.df;

    /** Observation parameters. The per-beam arrays use the first beam slot. **/
    info.ra = scan->source.ra_app;
    info.dec = scan->source.dec_app;
    info.source = getstr(scan->source.object);
    info.observer = getstr(scan->proj.observer);
    info.gtaccode = getstr(scan->proj.code);
    info.gtactitle = getstr(scan->proj.title);
    info.nstokes = gen->NStokes[0];
    int beamtype = gen->BeamType[0];
    info.beammode = (beamtype >= 1 && beamtype <= NBEAMTYPES) ? BEAMTYPES[beamtype - 1] : "UNKNOWN";

    /** Antenna masks and antennas. **/
    info.antmaskpol1 = (unsigned int)gen->GAC_maskP1;
    info.antmaskpol2 = (unsigned int)gen->GAC_maskP2;
    info.antspol1 = antsfrommask(info.antmaskpol1);
    info.antspol2 = antsfrommask(info.antmaskpol2);

    /** Beam steering parameters. **/
    const BeamSteeringType* steer = &(gen->BeamSteeringParams);
    info.nbeams = steer->nSteeringBeams;
    info.npcbaselines = steer->nPCBaselines;
    info.nbeamspernode = steer->nSteeringBeamsPerNode;
    for (int i = 0; i < info.nbeamspernode; ++i) {
      int b = info.beamid * info.nbeamspernode + i;
      if (b < 0 || b >= MAX_BM_STEER) throw std::runtime_error("BEAM INDEX OUT OF RANGE. ABORT.");
      info.beamras.push_back(steer->RA[b]);
      info.beamdecs.push_back(steer->DEC[b]);
    }
    return info;
  }

  void writehdr(BeamHeaderType* hdr, const HeaderInfo& info) {
    if (hdr == nullptr) throw std::runtime_error("NULL HEADER. ABORT.");
    ScanInfoType* scan = &(hdr->ScanTab[0]);
    BeamGenType* gen = &(hdr->BeamGenHdr);

    /** Beam and host parameters. **/
    gen->BeamHostID = info.hostid;
    putstr(gen->BeamHostName, info.hostname);

    /** Data parameters. These are chosen so that parsehdr gives back the same values. **/
    hdr->corr.corrpar.channels = info.nf;
    hdr->corr.corrpar.f_step = (float)(info.df * 1e6);
    scan->source.net_sign[0] = info.flipped ? -1 : 1;
    scan->source.freq[0] = (info.flipped ? info.fh - info.bw : info.fh) * 1e6;
    hdr->corr.daspar.gsb_final_bw = 1;
    hdr->corr.daspar.gsb_acq_bw = info.bw;
    hdr->corr.corrpar.clock = (float)(2.0 * info.bw * 1e6);
    gen->SampInterval = info.dt * hdr->corr.corrpar.clock / hdr->corr.daspar.gsb_final_bw;
    gen->PostTimeInt[0] = 1;
    gen->PostFreqInt[0] = 1;

    /** Observation parameters. **/
    scan->source.ra_app = info.ra;
    scan->source.dec_app = info.dec;
    putstr(scan->source.object, info.source);
    putstr(scan->proj.observer, info.observer);
    putstr(scan->proj.code, info.gtaccode);
    putstr(scan->proj.title, info.gtactitle);
    gen->NStokes[0] = info.nstokes;
    gen->BeamType[0] = 0;
    for (int i = 0; i < NBEAMTYPES; ++i)
      if (info.beammode == BEAMTYPES[i]) gen->BeamType[0] = i + 1;

    /** Antenna masks. **/
    gen->GAC_maskP1 = (int)info.antmaskpol1;
    gen->GAC_maskP2 = (int)info.antmaskpol2;

    /** Beam steering parameters. **/
    BeamSteeringType* steer = &(gen->BeamSteeringParams);
    steer->nSteeringBeams = info.nbeams;
    steer->nPCBaselines = info.npcbaselines;
    steer->nSteeringBeamsPerNode = (short)info.nbeamspernode;
    for (int i = 0; i < info.nbeamspernode; ++i) {
      int b = info.beamid * info.nbeamspernode + i;
      if (b < 0 || b >= MAX_BM_STEER) throw std::runtime_error("BEAM INDEX OUT OF RANGE. ABORT.");
      if ((size_t)i < info.beamras.size()) steer->RA[b] = (float)info.beamras[i];
      if ((size_t)i < info.beamdecs.size()) steer->DEC[b] = (float)info.beamdecs[i];
    }
  }

  void flipband(BeamHeaderType* hdr) {
    if (hdr == nullptr) throw std::runtime_error("NULL HEADER. ABORT.");
    SourceParType* src = &(hdr->ScanTab[0].source);
    /** As in Ares: going from net_sign = -1 to +1 moves freq up by the bandwidth. **/
    double shift = (1e6 * hdr->corr.daspar.gsb_acq_bw) / hdr->corr.daspar.gsb_final_bw;
    if (src->net_sign[0] != -1) shift = -shift;
    src->net_sign[0] *= -1;
    src->net_sign[1] *= -1;
    src->freq[0] += shift;
    src->freq[1] += shift;
  }
}  // namespace shazam
