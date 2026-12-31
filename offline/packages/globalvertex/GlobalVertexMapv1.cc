#include "GlobalVertexMapv1.h"

#include "GlobalVertex.h"
#include "GlobalVertexMap.h"
#include "Vertex.h"

#include <algorithm>
#include <utility>  // for pair, make_pair

GlobalVertexMapv1::~GlobalVertexMapv1()
{
  clear();
}

void GlobalVertexMapv1::identify(std::ostream& os) const
{
  os << "GlobalVertexMapv1: size = " << _map.size() << std::endl;
  for (const auto& m : _map)
  {
    m.second->identify(os);
  }
  return;
}

void GlobalVertexMapv1::clear()
{
  for (const auto& iter : _map)
  {
    delete iter.second;
  }
  _map.clear();
  return;
}

const GlobalVertex* GlobalVertexMapv1::get(unsigned int id) const
{
  ConstIter iter = _map.find(id);
  if (iter == _map.end())
  {
    return nullptr;
  }
  return iter->second;
}

GlobalVertex* GlobalVertexMapv1::get(unsigned int id)
{
  Iter iter = _map.find(id);
  if (iter == _map.end())
  {
    return nullptr;
  }
  return iter->second;
}

std::vector<GlobalVertex*> GlobalVertexMapv1::get_gvtxs_with_type(std::vector<GlobalVertex::VTXTYPE> types)
{
  std::vector<GlobalVertex*> vertices;
  for(GlobalVertex::VTXTYPE type : types)
    {
      if (type == GlobalVertex::SVTX_TRIGGER)
      {
        // track vertices of the triggered crossing, most tracks first
        std::vector<std::pair<size_t, GlobalVertex*>> triggered;
        for (const auto& [id, gvtx] : _map)
        {
          auto svtx = gvtx->find_vertexes(GlobalVertex::SVTX);
          if (svtx == gvtx->end_vertexes() || svtx->second.empty())
          {
            continue;
          }
          const Vertex* vtx = svtx->second.front();
          if (vtx->get_beam_crossing() == 0)
          {
            triggered.emplace_back(vtx->size_tracks(), gvtx);
          }
        }
        std::stable_sort(triggered.begin(), triggered.end(), [](const auto& a, const auto& b) { return a.first > b.first; });
        for (const auto& [ntracks, gvtx] : triggered)
        {
          vertices.push_back(gvtx);
        }
        if (!vertices.empty()) { break; }
        continue;
      }
      // start again for every type, otherwise only the first type is ever searched
      Iter iter = _map.begin();
      while(iter != _map.end())
	{
	  GlobalVertex::VertexIter it = iter->second->find_vertexes(type);
	  if(it != iter->second->end_vertexes())
	    {
	      vertices.push_back(iter->second);
	    }
	  ++iter;
	}
      if(!vertices.empty()) { break; }
    }
  
  return vertices;
}

GlobalVertex* GlobalVertexMapv1::insert(GlobalVertex* vertex)
{
  unsigned int index = vertex->get_id();
  _map[index] = vertex;
  return _map[index];
}

void GlobalVertexMapv1::CopyTo(GlobalVertexMap* to_global)
{
  for (auto const& it : _map)
  {
    GlobalVertex* glvtx = dynamic_cast<GlobalVertex*>(it.second->CloneMe());
    glvtx->clear_vtxs();
    glvtx->set_id(to_global->size());
    for (GlobalVertex::ConstVertexIter iter = it.second->begin_vertexes(); iter != it.second->end_vertexes(); ++iter)
    {
      for (const auto& vertex : iter->second)
      {
        glvtx->clone_insert_vtx(iter->first, vertex);
        to_global->insert(glvtx);
      }
    }
  }
}
