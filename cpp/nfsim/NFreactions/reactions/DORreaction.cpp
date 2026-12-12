


#include "reaction.hh"
#include <cmath>
#include <set>
#include <stdexcept>

#define DEBUG_MESSAGE 0


using namespace std;
using namespace NFcore;

namespace {
void validateDorRateFactor(const string &rxnName, double value) {
	if (!std::isfinite(value) || value < 0.0) {
		throw std::domain_error(
			"NFsim local function reaction '" + rxnName +
			"' produced a negative or non-finite propensity factor (here " +
			std::to_string(value) +
			"); reaction propensities must be finite and non-negative");
	}
}
} // namespace


//should also accept list of local functions and list of PointerNames for each of the functions...
DORRxnClass::DORRxnClass(
		string name,
		double baseRate,
		string baseRateName,
		TransformationSet *transformationSet,
		CompositeFunction *function,
		vector <string> &lfArgumentPointerNameList, System *s) :
	ReactionClass(name,baseRate,baseRateName,transformationSet,s)
{
//	cout<<"ok, here we go..."<<endl;
	vector <TemplateMolecule *> dorMolecules;

	//////////////////////////////////////////////////////////////////////////////////////////
	//Step 1: Find the DOR reactant, and make sure there is only one.  DOR reactants
	//can be found because they have a LocalFunctionPointer Transformation that keeps
	//information about the pointer onto either a reactant species or a particular molecule
	//in the pattern.
	this->DORreactantIndex = -1;
	for(int r=0; (unsigned)r<n_reactants; r++) {
		for(int i=0; i<transformationSet->getNumOfTransformations(r); i++) {
			Transformation *transform = transformationSet->getTransformation(r,i);
//			cout<<"found transformation of type: "<<transform->getType()<<" for reactant: "<<r<<endl;
			if((unsigned)transform->getType()==TransformationFactory::LOCAL_FUNCTION_REFERENCE) {

				if(DORreactantIndex==-1)
				{
					if ( transformationSet->getTemplateMolecule(r)->getMoleculeType()->isPopulationType() )
					{   // DOR reactant is a population!
						cout<<"Error when creating DORRxnClass: "<<name<<endl;
						cout<<"DOR reactant cannot be a population type."<<endl;
						throw std::runtime_error("NFsim runtime error in NFreactions/reactions/DORreaction.cpp:46");
					}

					DORreactantIndex=r;
				}
				else if(DORreactantIndex!=r) {
					cout<<"Error when creating DORRxnClass: "<<name<<endl;
					cout<<"DOR reactions currently only support one DOR reactant.  This means that you can"<<endl;
					cout<<"only have a pointer to one or the other of the two reactants, but not both."<<endl;
					throw std::runtime_error("NFsim runtime error in NFreactions/reactions/DORreaction.cpp:55");
				}
			}
		}
	}
	if(DORreactantIndex==-1) {
		cout<<"Error when creating DORRxnClass: "<<name<<endl;
		cout<<"You don't have any pointers onto the Molecules or Species, so you can't have a local function!"<<endl;
		cout<<"That means that this is not a DOR reaction at all!"<<endl;
		throw std::runtime_error("NFsim runtime error in NFreactions/reactions/DORreaction.cpp:64");
	}

	if(DEBUG_MESSAGE)cout<<"I determined that the DOR reactant is in fact: "<<DORreactantIndex<<endl;
	if(DEBUG_MESSAGE)cout<<"N_reactants: "<<transformationSet->getNreactants()<<endl;

	//////////////////////////////////////////////////////////////////////////////////////////
	//Step 2: Some bookkeeping so that we can quickly get the function values from a mapping set
	// Now that we have found the DOR reactant, which can potentially have multiple functions, lets
	// figure out which functions apply to which
	// vector <int> indexIntoMappingSet;  //list of the index into the transformations for each of the local functions
	//vector <double> localFunctionValue;  //list of the value of each of the local functions needed to evaluate
	                                    //the rate law
	//Array to double check that we have used all pointer references we have created
	bool *hasMatched = new bool [transformationSet->getNumOfTransformations(DORreactantIndex)];
	for(int i=0; i<transformationSet->getNumOfTransformations(DORreactantIndex); i++) hasMatched[i]=false;

	//make sure that we have the right number of functions and argument names
	if((unsigned)function->getNumOfArgs()!=lfArgumentPointerNameList.size()) {
		cout<<"Error when creating DORRxnClass: "<<name<<endl;
		cout<<"Number of arguments and LocalFunctionArgumentPointerNameList size do not match!"<<endl;
		throw std::runtime_error("NFsim runtime error in NFreactions/reactions/DORreaction.cpp:85");
	}


	//
	this->n_argMolecules=lfArgumentPointerNameList.size();
	argIndexIntoMappingSet =  new int [n_argMolecules];
	argMappedMolecule = new Molecule *[n_argMolecules];
	argScope = new int [n_argMolecules];


	for(int i=0; i<(int)lfArgumentPointerNameList.size(); i++) {
//		cout<<"Received local function arg: "<< lfArgumentPointerNameList.at(i)<<endl;
//		cout<<" Takes as argument this thang: "<< lfArgumentPointerNameList.at(i)<<endl;

		//Now search for the function argument...
		bool match = false;
		for(int k=0; k<transformationSet->getNumOfTransformations(DORreactantIndex); k++) {
			Transformation *transform = transformationSet->getTransformation(DORreactantIndex,k);
			if((unsigned)transform->getType()==TransformationFactory::LOCAL_FUNCTION_REFERENCE) {
				LocalFunctionReference *lfr = static_cast<LocalFunctionReference*>(transform);
				if(lfr->getPointerName()==lfArgumentPointerNameList.at(i)) {
					//cout<<"Found a match here!"<<endl;
					//cout<<"found scope should be: "<<lfr->getFunctionScope()<<endl;
					//If we got here, we found a match, so remember the index of the transformation
					//so we can quickly get the value of the function for any mapping object we try
					//to push on the reactant Tree.

					argIndexIntoMappingSet[i] =  k;
					argMappedMolecule[i] = 0;
					argScope[i] = lfr->getFunctionScope();


					//this->lfList.push_back(lfList.at(i));
					//localFunctionValue.push_back(0);
					//indexIntoMappingSet.push_back(k);
					hasMatched[k]=true;
					match=true;
				}
			}
		}
		if(!match){  //If there was no match found, then we've got issues...
			cout<<"Error when creating DOR reaction: "<<name<<endl;
			cout<<"Could not find a match in the templateMolecules for the pointer reference to species/molecule: ";
			cout<<lfArgumentPointerNameList.at(i)<<endl;
			throw std::runtime_error("NFsim runtime error in NFreactions/reactions/DORreaction.cpp:130");
		}
	}

	//Just send out a warning if we didn't use one of the pointer references we were given
	for(int k=0; k<transformationSet->getNumOfTransformations(DORreactantIndex); k++) {
		Transformation *transform = transformationSet->getTransformation(DORreactantIndex,k);
		if((unsigned)transform->getType()==TransformationFactory::LOCAL_FUNCTION_REFERENCE) {
			if(!hasMatched[k]) {
				cout<<endl<<"Warning!  when creating DORrxnClass: "<<name<<endl;
				cout<<"Pointer reference: "<<  static_cast<LocalFunctionReference*>(transform)->getPointerName();
				cout<<" that was provided is not used in the local function definition."<<endl;
	}	}	}


	delete [] hasMatched;

	//////////////////////////////////////////////////////////////////////////////////////////
	///  Step 3: Wheh! now we can finally get on the business of creating the reactant lists
	///  and the reactant tree and setting the usual reactionClass parameters

	//Remember that we are a DOR ReactionClass
	this->reactionType = ReactionClass::DOR_RXN;

	//Set up the reactant tree
	//reactantTree = new ReactantTree(this->DORreactantIndex,transformationSet,4);
	reactantTree = new ReactantTree(this->DORreactantIndex,transformationSet,32,this->system);
	msPairBuffer = new MappingSet*[2];

	//Set up the reactantLists
	reactantLists = new ReactantList *[n_reactants];
	for(unsigned int r=0; r<n_reactants; r++) {
		reactantLists[r] = 0;
		if((signed)r!=this->DORreactantIndex)
			reactantLists[r]=(new ReactantList(r,transformationSet,25,this->system));
	}

	//Initialize a to zero
	this->a=0;


	//Set the actual function
	this->cf = function;
	this->hasRefreshedTimeDependentLocalFunctions = false;
	this->lastTimeDependentLocalFunctionRefresh = 0.0;

	//Add type I molecule dependencies, so that when this function
	//is reevaluated on a molecule, the molecule knows to update this reaction.
	//Register the DOR reactant and any mapped argument molecule types.
	std::set<MoleculeType *> registeredDeps;
	auto registerDep = [&](MoleculeType *mt) {
		if (mt != nullptr && registeredDeps.insert(mt).second) {
			cf->addTypeIMoleculeDependency(mt);
		}
	};
	registerDep(reactantTemplates[DORreactantIndex]->getMoleculeType());
	for (int i = 0; i < this->n_argMolecules; ++i) {
		Transformation *tr = transformationSet->getTransformation(
				DORreactantIndex, argIndexIntoMappingSet[i]);
		if (tr != nullptr && tr->getTemplateMolecule() != nullptr) {
			registerDep(tr->getTemplateMolecule()->getMoleculeType());
		}
	}
	if (cf != nullptr && s != nullptr) {
		cf->setGlobalObservableDependency(this, s);
	}

}

DORRxnClass::DORRxnClass(
		string name,
		double baseRate,
		string baseRateName,
		TransformationSet *transformationSet,
		int dorReactantIndex,
		System *s) :
	ReactionClass(name,baseRate,baseRateName,transformationSet,s),
	cf(0),
	DORreactantIndex(dorReactantIndex),
	n_argMolecules(0),
	argIndexIntoMappingSet(0),
	argMappedMolecule(0),
	argScope(0)
{
	/* This constructor is deliberately limited to the same single weighted
	 * reactant model used by ordinary DOR reactions. EnergyRxnClass uses it
	 * only for two-reactant binding rules and one-reactant reverse rules. */
	if (dorReactantIndex < 0 || dorReactantIndex >= (int)n_reactants) {
		cerr << "Invalid weighted reactant index when creating DOR reaction: "
		     << name << endl;
		throw std::runtime_error("NFsim runtime error in NFreactions/reactions/DORreaction.cpp:207");
	}
	if (transformationSet->getTemplateMolecule((unsigned)dorReactantIndex)
			->getMoleculeType()->isPopulationType()) {
		cerr << "A weighted DOR reactant cannot be a population type: "
		     << name << endl;
		throw std::runtime_error("NFsim runtime error in NFreactions/reactions/DORreaction.cpp:213");
	}

	reactionType = ReactionClass::DOR_RXN;
	reactantTree = new ReactantTree(dorReactantIndex,transformationSet,32,this->system);
	msPairBuffer = new MappingSet *[n_reactants > 2 ? n_reactants : 2];
	reactantLists = new ReactantList *[n_reactants];
	for (unsigned int r=0; r<n_reactants; r++) {
		reactantLists[r] = 0;
		if ((int)r != dorReactantIndex)
			reactantLists[r] = new ReactantList(r,transformationSet,25,this->system);
	}
	a = 0;
}

DORRxnClass::DORRxnClass(
		string name,
		double baseRate,
		string baseRateName,
		TransformationSet *transformationSet,
		int dorReactantIndex,
		System *s,
		unsigned int reactantListInitialCapacity,
		unsigned int reactantTreeInitialCapacity,
		bool allocateReactantLists) :
	ReactionClass(name,baseRate,baseRateName,transformationSet,s),
	cf(0),
	DORreactantIndex(dorReactantIndex),
	n_argMolecules(0),
	argIndexIntoMappingSet(0),
	argMappedMolecule(0),
	argScope(0)
{
	if (dorReactantIndex < 0 || dorReactantIndex >= (int)n_reactants) {
		cerr << "Invalid weighted reactant index when creating DOR reaction: "
		     << name << endl;
		throw std::runtime_error("NFsim runtime error in NFreactions/reactions/DORreaction.cpp:249");
	}
	if (transformationSet->getTemplateMolecule((unsigned)dorReactantIndex)
			->getMoleculeType()->isPopulationType()) {
		cerr << "A weighted DOR reactant cannot be a population type: "
		     << name << endl;
		throw std::runtime_error("NFsim runtime error in NFreactions/reactions/DORreaction.cpp:255");
	}

	reactionType = ReactionClass::DOR_RXN;
	reactantTree = new ReactantTree(
			dorReactantIndex, transformationSet, reactantTreeInitialCapacity,
			this->system);
	msPairBuffer = new MappingSet *[n_reactants > 2 ? n_reactants : 2];
	reactantLists = new ReactantList *[n_reactants];
	for (unsigned int r=0; r<n_reactants; r++) {
		reactantLists[r] = 0;
		if ((int)r != dorReactantIndex && allocateReactantLists)
			reactantLists[r] = new ReactantList(
					r, transformationSet, reactantListInitialCapacity, this->system);
	}
	a = 0;
}

DORRxnClass::~DORRxnClass() {

	for(unsigned int r=0; r<n_reactants; r++) {
		if(this->DORreactantIndex!=r)
			delete reactantLists[r];
	}

	delete [] reactantLists;
	delete reactantTree;

	delete [] argIndexIntoMappingSet;
	delete [] argMappedMolecule;
	delete [] argScope;
	delete [] msPairBuffer;

}

void DORRxnClass::init() {

	//Here we have to tell the molecules that they are part of this function
	//and for single molecule functions, we have to tell them also that they are in
	//this function, so they need to update thier value should they be transformed
	for(unsigned int r=0; r<n_reactants; r++)
	{
		reactantTemplates[r]->getMoleculeType()->addReactionClass(this,r);
	}
}



void DORRxnClass::remove(Molecule *m, unsigned int reactantPos)
{
	//cout<<"removing from a DOR!!"<<endl;
	if(reactantPos==(unsigned)this->DORreactantIndex) {
		//if(DEBUG_MESSAGE)cout<<" ... as a DOR"<<endl;

		// handle the DOR reactant
		int rxnIndex = m->getMoleculeType()->getRxnIndex(this,reactantPos);
		if(m->getRxnListMappingId(rxnIndex)>=0) {
			//cout<<"was in the tree, so we should remove"<<endl;
			reactantTree->removeMappingSet(m->getRxnListMappingId(rxnIndex));
			m->setRxnListMappingId(rxnIndex,Molecule::NOT_IN_RXN);
		}
	} else {

		// handle it normally...
		//if(DEBUG_MESSAGE)cout<<" ... as a normal reactant"<<endl;
		ReactantList *rl = reactantLists[reactantPos];
		int rxnIndex = m->getMoleculeType()->getRxnIndex(this,reactantPos);
		if(m->getRxnListMappingId(rxnIndex)>=0) {
			rl->removeMappingSet(m->getRxnListMappingId(rxnIndex));
			m->setRxnListMappingId(rxnIndex,Molecule::NOT_IN_RXN);
		}
	}
	//if(DEBUG_MESSAGE)cout<<"finished removing"<<endl;
}

int DORRxnClass::checkForCollision(Molecule *m, MappingSet* ms, int rxnIndex){
	
	const MappingIdSet& tempSet = m->getRxnListMappingSet(rxnIndex);
	for(MappingIdSet::const_iterator it= tempSet.begin();it!= tempSet.end(); ++it){
		MappingSet* ms2 = reactantTree->getMappingSet(*it);
		if(MappingSet::checkForEquality(ms,ms2)){
			return *it;
		}
	}
	return -1;


}

bool DORRxnClass::tryToAdd(Molecule *m, unsigned int reactantPos) {
	if (system != 0 && system->isProfilingEnabled())
		system->recordProfileMatchCandidate();

	if(DEBUG_MESSAGE)cout<<endl<<endl<<"adding molecule to DORRxnClass"<<endl;
	if(DEBUG_MESSAGE)m->printDetails();
	if (countsOncePerComplex(reactantPos) && m->getComplexID() >= 0 && m->getComplex() != 0) {
		if (reactantPos == (unsigned)DORreactantIndex)
			reactantTree->noteMappedComplexSize(m->getComplex()->getComplexSize());
		else
			reactantLists[reactantPos]->noteMappedComplexSize(m->getComplex()->getComplexSize());
	}
	if(reactantPos==(unsigned)this->DORreactantIndex) {
		if(DEBUG_MESSAGE)cout<<" ... as a DOR "<<this->name<<endl;
		//cout<<"RxnListMappingId: "<<m->getRxnListMappingId(m->getMoleculeType()->getRxnIndex(this,reactantPos))<<endl;

		// handle the DOR reactant
		int rxnIndex = m->getMoleculeType()->getRxnIndex(this,reactantPos);

		if(DEBUG_MESSAGE)cout<<"trying to add to the tree:"<<endl;

		if(reactantTree->getHasClonedMappings()) {
			while(m->getRxnListMappingId(rxnIndex)>=0) {
				if(DEBUG_MESSAGE)cout<<"removing"<<endl;
				reactantTree->removeMappingSet(m->getRxnListMappingId(rxnIndex));
				m->deleteRxnListMappingId(rxnIndex,m->getRxnListMappingId(rxnIndex));
			}
		}
		//JJT: keep a list containing those mapping sets that will be deleted
		MappingIdSet deleteMs = m->getRxnListMappingSet(rxnIndex);
		symmetricMappingSet.clear();
		if(m->getRxnListMappingId(rxnIndex)>=0) {
			/* JJT: this branch contains those reactions for which a reaction and a molecule had been mapped together before
			*  in a previous cycle. However it is not sufficient to just check if they still mapped, it is necessary to see if 
			*  they still map the same way
			*  or whether some of the mappings are still valid (or there are new mappings to this reation from molecule <m>)
			*/
			
			if(DEBUG_MESSAGE)cout<<"was in the tree, so checking if we should remove"<<endl;
			MappingSet *ms = reactantTree->pushNextAvailableMappingSet();

			comparisonResult = reactantTemplates[reactantPos]->compare(m,reactantTree,ms,false,&symmetricMappingSet);

			if(!comparisonResult) {
				reactantTree->removeMappingSet(ms->getId());
				//JJT: removes any symmetric mapping sets that might have been added since we are not using them
				for(vector<MappingSet *>::iterator it=symmetricMappingSet.begin();it!=symmetricMappingSet.end();++it){
					reactantTree->removeMappingSet((*it)->getId());
				}
			} else {
				//JJT: checking if the mapping set we found is new 
				if (symmetricMappingSet.size() >0){
					//JJT: delete ms since symmetricMappingSet contains all the mapping information we need
					reactantTree->removeMappingSet(ms->getId());
					for(vector<MappingSet *>::iterator it=symmetricMappingSet.begin();it!=symmetricMappingSet.end();++it){
						int mapIndex = checkForCollision(m,*it,rxnIndex);
						if(mapIndex >= 0){
							//JJT: the agent already contains this mapping, so keep  the old one
							deleteMs.erase(mapIndex);
							reactantTree->removeMappingSet((*it)->getId());
						}
						else{
							//JJT: new mapping and we are keeping it, so evaluate the function and confirm the push
							double localFunctionValue = this->evaluateLocalFunctions(*it);

							if(DEBUG_MESSAGE)cout<<"local function value is: "<<localFunctionValue<<endl;
							reactantTree->confirmPush((*it)->getId(),localFunctionValue);
							m->setRxnListMappingId(rxnIndex,(*it)->getId());
							if(DEBUG_MESSAGE){
								cout<<"mapping..."<<endl;
								(*it)->printDetails();
							}
						}

					}


				}
				else{
					/*int mapIndex = checkForCollision(m,ms,rxnIndex);
					if(mapIndex >= 0){
						if(DEBUG_MESSAGE)cout<<"not removing "<<mapIndex<<endl;
						deleteMs.erase(mapIndex);
						reactantTree->removeMappingSet(ms->getId());
						if (deleteMs.size() == 0)
							break;
					}
					else{*/
						//m->setRxnListMappingId(rxnIndex,-1);
						//JJT: If instead the mapping information is a single mapping contained in <ms>...
						double localFunctionValue = this->evaluateLocalFunctions(ms);
						reactantTree->confirmPush(ms->getId(),localFunctionValue);
						m->setRxnListMappingId(rxnIndex,ms->getId());
						if(DEBUG_MESSAGE){
							cout<<"setting new mapping..."<<endl;
							ms->printDetails();
						}
						//deleteMs.clear()
					}
				
			}

			for(MappingIdSet::iterator it=deleteMs.begin();it!=deleteMs.end(); ++it){
				if(DEBUG_MESSAGE)cout<<"removing..."<<*it<<endl;
				m->deleteRxnListMappingId(rxnIndex,*it);
				reactantTree->removeMappingSet(*it);
			}

				//if(!comparisonResult.second)
				//	break;

			
			//delete all mappings that were no longer found to match between a molecule and a species

		} else {
			if(DEBUG_MESSAGE)cout<<"wasn't in the tree, so trying to push and compare"<<endl;
			MappingSet *ms = reactantTree->pushNextAvailableMappingSet();
			if(DEBUG_MESSAGE)cout<<"calling comparsion method"<<endl;
			if(DEBUG_MESSAGE)m->printDetails();

			comparisonResult = reactantTemplates[reactantPos]->compare(m,reactantTree,ms,false,&symmetricMappingSet);
			if(!comparisonResult) {
				if(DEBUG_MESSAGE)cout<<"shouldn't be in the tree, so we pop"<<endl;
				reactantTree->removeMappingSet(ms->getId());
			} else {
				if(DEBUG_MESSAGE)cout<<"should be in the tree, so confirm push."<<endl;
				if (symmetricMappingSet.size() >0){
					if(DEBUG_MESSAGE)cout<<"found multiple mappings because of a symmetric set of molecules."<<endl;
					reactantTree->removeMappingSet(ms->getId());
					for(vector<MappingSet *>::iterator it=symmetricMappingSet.begin();it!=symmetricMappingSet.end();++it){
						int mapIndex = checkForCollision(m,*it,rxnIndex);
						if(mapIndex >= 0){
							//the agent already contains this mapping
							if(DEBUG_MESSAGE)cout<<"not adding "<<mapIndex<<endl;
							reactantTree->removeMappingSet((*it)->getId());		
						}
						else{
							//we are keeping it, so evaluate the function and confirm the push
							double localFunctionValue = this->evaluateLocalFunctions(*it);
							if(DEBUG_MESSAGE)cout<<"local function value is: "<<localFunctionValue<<endl;
							reactantTree->confirmPush((*it)->getId(),localFunctionValue);
							m->setRxnListMappingId(rxnIndex,(*it)->getId());
							if(DEBUG_MESSAGE){
								cout<<"mapping..."<<endl;
								(*it)->printDetails();
							}
						}

					}
				}
				else{
					double localFunctionValue = this->evaluateLocalFunctions(ms);
					if(DEBUG_MESSAGE)cout<<"local function value is: "<<localFunctionValue<<endl;
					reactantTree->confirmPush(ms->getId(),localFunctionValue);
					m->setRxnListMappingId(rxnIndex,ms->getId());
					if(DEBUG_MESSAGE){
						cout<<"mapping..."<<endl;
						ms->printDetails();
					}
					
				}

				//if(!comparisonResult.second)
				//	break;

				//m->printDetails();
				//we are keeping it, so evaluate the function and confirm the push
				//double localFunctionValue = this->evaluateLocalFunctions(ms);
				//if(DEBUG_MESSAGE)cout<<"local function value is: "<<localFunctionValue<<endl;
				//reactantTree->confirmPush(ms->getId(),localFunctionValue);
				//m->setRxnListMappingId(rxnIndex,ms->getId());
			}

		}
	} else {

		//Get the specified reactantList
		ReactantList *rl = reactantLists[reactantPos];
		int rxnIndex = m->getMoleculeType()->getRxnIndex(this,reactantPos);

		if(rl->getHasClonedMappings()) {
			/*if(m->getRxnListMappingId(rxnIndex)>=0) {
				rl->removeMappingSet(m->getRxnListMappingId(rxnIndex));
				m->setRxnListMappingId(rxnIndex,Molecule::NOT_IN_RXN);
			}*/
			//JJT: accounting for the fact that we can now have multiple mappings
			while(m->getRxnListMappingId(rxnIndex)>=0) {
				rl->removeMappingSet(m->getRxnListMappingId(rxnIndex));
				m->deleteRxnListMappingId(rxnIndex,m->getRxnListMappingId(rxnIndex));
			}
		}

		//Here we get the standard update...
		if(m->getRxnListMappingId(rxnIndex)>=0) //If we are in this reaction...
		{
			if(!reactantTemplates[reactantPos]->compare(m)) {
				//cout<<"Removing molecule "<<m->getUniqueID()<<" which was at mappingSet: "<<m->getRxnListMappingId(rxnIndex)<<endl;
				rl->removeMappingSet(m->getRxnListMappingId(rxnIndex));
				m->setRxnListMappingId(rxnIndex,Molecule::NOT_IN_RXN);
			}

		} else {
			//Try to map it!
			MappingSet *ms = rl->pushNextAvailableMappingSet();
			comparisonResult = reactantTemplates[reactantPos]->compare(m,rl,ms);
			//if(!reactantTemplates[reactantPos]->compare(m,rl,ms)) {
			if(!comparisonResult){
				//we must remove, if we did not match.  This will also remove
				//everything that was cloned off of the mapping set
				rl->removeMappingSet(ms->getId());
			} else {
				m->setRxnListMappingId(rxnIndex,ms->getId());
			}
		}



//		// handle it normally...
//		//if(DEBUG_MESSAGE)cout<<" ... as a normal reactant"<<endl;
//		ReactantList *rl = reactantLists[reactantPos];
//		int rxnIndex = m->getMoleculeType()->getRxnIndex(this,reactantPos);
//		if(m->getRxnListMappingId(rxnIndex)>=0) {
//			if(!reactantTemplates[reactantPos]->compare(m)) {
//				rl->removeMappingSet(m->getRxnListMappingId(rxnIndex));
//				m->setRxnListMappingId(rxnIndex,Molecule::NOT_IN_RXN);
//			}
//		} else {
//			//try to map it.
//			MappingSet *ms = rl->pushNextAvailableMappingSet();
//			if(!reactantTemplates[reactantPos]->compare(m,rl,ms)) {
//				rl->popLastMappingSet();
//				//we just pushed, then popped, so molecule has not changed...
//			} else {
//				m->setRxnListMappingId(rxnIndex,ms->getId());
//			}
//		}
	}
	//if(DEBUG_MESSAGE)cout<<"finished adding"<<endl;
	return true;
}


int DORRxnClass::getReactantCount(unsigned int reactantIndex) const
{
	if(reactantIndex==(unsigned)this->DORreactantIndex) {
		return reactantTree->size();
	}
	return isPopulationType[reactantIndex] ?
		       reactantLists[reactantIndex]->getPopulation()
	         : reactantLists[reactantIndex]->size();
}


void DORRxnClass::collectReactantComplexKeys(unsigned int reactantIndex, vector<int> &out) const
{
	if (reactantIndex == (unsigned)this->DORreactantIndex) {
		for (int i = 0; i < reactantTree->size(); ++i) {
			MappingSet *ms = reactantTree->getMappingSetByIndex(static_cast<unsigned int>(i));
			if (!ms || ms->getNumOfMappings() == 0) continue;
			Mapping *m0 = ms->get(0);
			if (m0 && m0->getMolecule()) {
				out.push_back(ReactionClass::complexIdentityKey(m0->getMolecule()));
			}
		}
		return;
	}
	ReactantList *rl = reactantLists[reactantIndex];
	for (int i = 0; i < rl->size(); ++i) {
		MappingSet *ms = rl->getMappingSetByIndex(static_cast<unsigned int>(i));
		if (!ms || ms->getNumOfMappings() == 0) continue;
		Mapping *m0 = ms->get(0);
		if (m0 && m0->getMolecule()) {
			out.push_back(ReactionClass::complexIdentityKey(m0->getMolecule()));
		}
	}
}


int DORRxnClass::getCorrectedReactantCount(unsigned int reactantIndex) const
{
	if (countsOncePerComplex(reactantIndex)) {
		if (nonlinearCountsOncePerComplex(reactantIndex) &&
				reactantIndex < permutationSiblings.size() &&
				!permutationSiblings[reactantIndex].empty()) {
			return countUnionDistinctComplexes(reactantIndex);
		}
		if (reactantIndex == (unsigned)this->DORreactantIndex) {
			return countDistinctComplexes(reactantTree);
		}
		return countDistinctComplexes(reactantLists[reactantIndex]);
	}

	if(reactantIndex==(unsigned)this->DORreactantIndex) {
		return reactantTree->size();
	}

	return isPopulationType[reactantIndex] ?
			   std::max( reactantLists[reactantIndex]->getPopulation()
			             - identicalPopCountCorrection[reactantIndex], 0 )
			 : reactantLists[reactantIndex]->size();
}

/*
JJT: this function is called if the default mappingset information is sending the wrong parameter to the local function when using a species
scope label. for now the solution is to try every molecule referenced by the mapping set. This may be inefficient but it will only be as long
as the length of a pattern defined by the user (usually 5-6 mt long) multiplied by the lenght of the observable referenced by the local function,
so O(nm) with n, m <~ 6.
*/
double DORRxnClass::pickLocalFunctionParameter(MappingSet* ms, int index, vector <MoleculeType *>* type1_Mol, int* reactantCounts)
{
		for(unsigned int r=0; r<ms->getNumOfMappings(); r++)
		{
			for (auto it: *(type1_Mol)){
				if(it == ms->get(r)->getMolecule()->getMoleculeType()){
					try{
						this->argMappedMolecule[index] = ms->get(r)->getMolecule();
						return this->cf->evaluateOn(this->argMappedMolecule,this->argScope, reactantCounts, this->n_reactants);
						
					}
					catch(LocalFunctionException &lfe){
						if(lfe.getIndex() == index){
							continue;
						}
						else{
							return this->pickLocalFunctionParameter(ms, lfe.getIndex(), lfe.getType1_Mol(), reactantCounts);
						}
						
					}
				}
			}
		}
		// there is truly no possible mapping. User mistake prob, the error message could use somem improvement
		cout<<"Internal error in LocalFunction::evaluateOn()! Trying to evaluate a function with unknown scope."<<endl;
		throw std::runtime_error("NFsim runtime error in NFreactions/reactions/DORreaction.cpp:647");

}
//This function takes a given mappingset and looks up the value of its local
//functions based on the local functions that were defined
double DORRxnClass::evaluateLocalFunctions(MappingSet *ms)
{
	//Go through each function, and set the value of the function
	//this->argMappedMolecule
	//cout<<"\t\t\t\tDORRxnClass::evaluateLocalFunctions()"<<endl;
	//cout<<"dor is reevaluating its function."<<endl;

	//Grab the molecules needed for the local function to evaluate
	//default initialization


	for(int i=0; i<this->n_argMolecules; i++) {
		//cout<<"here."<<endl;
		//cout<<"\t\t\t\t\t"<<i<<": argMappedMolecule="<<argMappedMolecule[i]<<" argIndexIntoMappingSet="<<argIndexIntoMappingSet[i]<<endl;
		this->argMappedMolecule[i] = ms->get(this->argIndexIntoMappingSet[i])->getMolecule();
		//cout<<"\t\t\t\t\t"<<"argMappedMoleculeType="<<argMappedMolecule[i]->getMoleculeTypeName()<<endl;
		//cout<<"\t\t\t\t\t"<<"argMappedMoleculeScope="<<argScope[i]<<endl;
	}

	//cout<<"done setting molecules, so know calling the composite function evaluate method."<<endl;
	int * reactantCounts = new int[this->n_reactants];
	for(unsigned int r=0; r<n_reactants; r++) {
		reactantCounts[r] = getCorrectedReactantCount(r);
	}
	double value;
	try{
		value = this->cf->evaluateOn(argMappedMolecule,argScope, reactantCounts, n_reactants);
	}
	catch(LocalFunctionException &lfe){
		//the parameter sent in argMappedMolecule cannot be mapped to an observable in the local function
		//solution here: just try everything taht we reference in ms for the parameter in question
		value = this->pickLocalFunctionParameter(ms, lfe.getIndex(), lfe.getType1_Mol(), reactantCounts);
	}
	endloop:
	delete [] reactantCounts;
	//cout<<"\t\t\t\t\t"<<"composite function value="<<value<<endl;
	validateDorRateFactor(name, value);

	return value;

	/*Molecule

	for(int i=0; i<(signed)lfList.size(); i++) {
		Molecule *molObject = ms->get(this->indexIntoMappingSet.at(i))->getMolecule();
		int index = lfList.at(i)->getIndexOfTypeIFunctionValue(molObject);
		this->localFunctionValue.at(i)=molObject->getLocalFunctionValue(index);
		//cout<<"found that local function: "<<getName()<<" evaluates to: " <<localFunctionValue.at(i)<<endl;
	}
	return this->localFunctionValue.at(0);
	*/
}


double DORRxnClass::update_a() {
	refreshTimeDependentLocalFunctions();
	bool reactantCountDirty = false;
	if (cf != nullptr && cf->getNumOfReactantCounts() > 0) {
		if (lastEvaluatedReactantCounts.size() != n_reactants) {
			lastEvaluatedReactantCounts.resize(n_reactants, -1);
		}
		for (unsigned int r = 0; r < n_reactants; ++r) {
			const int currentCount = getCorrectedReactantCount(r);
			if (lastEvaluatedReactantCounts[r] != currentCount) {
				lastEvaluatedReactantCounts[r] = currentCount;
				reactantCountDirty = true;
			}
		}
	}
	if (globalObsDirty || reactantCountDirty) {
		globalObsDirty = false;
		for (int i = 0; i < reactantTree->size(); ++i) {
			MappingSet *ms = reactantTree->getMappingSetByIndex(static_cast<unsigned int>(i));
			if (ms == nullptr) continue;
			reactantTree->updateValue(ms->getId(), evaluateLocalFunctions(ms));
		}
	}
	if (useRuleMonkey) {
		a = exactRuleMonkey_a();
		return a;
	}
	a = baseRate;
	for(unsigned int i=0; i<n_reactants; i++) {
		if(i!=DORreactantIndex) {
			a*=(double)getCorrectedReactantCount(i);
		} else {
			a *= countsOncePerComplex(i)
					? perComplexRateFactorSum(reactantTree)
					: reactantTree->getRateFactorSum();
		}
	}
	a *= siblingComplexScaleFactor(DORreactantIndex);
	return a;
}

void DORRxnClass::refreshTimeDependentLocalFunctions() {
	if (cf == nullptr || !cf->hasTimeDependentLocalFunction()) return;
	const double currentTime = system->getCurrentTime();
	if (hasRefreshedTimeDependentLocalFunctions &&
		lastTimeDependentLocalFunctionRefresh == currentTime) {
		return;
	}
	hasRefreshedTimeDependentLocalFunctions = true;
	lastTimeDependentLocalFunctionRefresh = currentTime;
	for (int i = 0; i < reactantTree->size(); ++i) {
		MappingSet *ms = reactantTree->getMappingSetByIndex(static_cast<unsigned int>(i));
		if (ms == nullptr) continue;
		reactantTree->updateValue(ms->getId(), evaluateLocalFunctions(ms));
	}
}

double DORRxnClass::exactRuleMonkey_a()
{
	if(this->totalRateFlag) {
		double exact_a = baseRate;
		for(unsigned int i=0; i<n_reactants; i++) {
			if(getCorrectedReactantCount(i)==0) exact_a = 0.0;
		}
		return exact_a;
	}

	double validCombinations = 0.0;
	if (n_reactants == 0) {
		validCombinations = 1.0;
	} else if (n_reactants == 1) {
		if (0 == DORreactantIndex) {
			validCombinations = countsOncePerComplex(0)
					? perComplexRateFactorSum(reactantTree)
					: reactantTree->getRateFactorSum();
		} else {
			validCombinations = getCorrectedReactantCount(0);
		}
	} else if (n_reactants == 2) {
		static thread_local vector<MappingSet*> reps0, reps1;
		static thread_local vector<int> idx0, idx1;
		if (0 == DORreactantIndex)
			collectReactantRepresentatives(reactantTree, countsOncePerComplex(0), reps0, &idx0);
		else
			collectReactantRepresentatives(reactantLists[0], countsOncePerComplex(0), reps0, &idx0);
		if (1 == DORreactantIndex)
			collectReactantRepresentatives(reactantTree, countsOncePerComplex(1), reps1, &idx1);
		else
			collectReactantRepresentatives(reactantLists[1], countsOncePerComplex(1), reps1, &idx1);
		double totalCombinations = 1.0;
		for(unsigned int i=0; i<n_reactants; i++) {
			if(i!=DORreactantIndex) {
				totalCombinations *= (double)(countsOncePerComplex(i)
						? countSelfDistinctComplexes(i)
						: getCorrectedReactantCount(i));
			} else {
				totalCombinations *= countsOncePerComplex(i)
						? perComplexRateFactorSum(reactantTree)
						: reactantTree->getRateFactorSum();
			}
		}

		double invalidCombinations = 0;

		for (size_t i = 0; i < reps0.size(); ++i) {
			msPairBuffer[0] = reps0[i];
			for (size_t j = 0; j < reps1.size(); ++j) {
				msPairBuffer[1] = reps1[j];
				
				if (!transformationSet->checkMolecularity(msPairBuffer)) {
				double weight = 1.0;
					if (0 == DORreactantIndex) {
						weight = reactantTree->getRateFactor(idx0[i]);
					} else if (1 == DORreactantIndex) {
						weight = reactantTree->getRateFactor(idx1[j]);
					}
					invalidCombinations += weight;
				}
			}
		}
		validCombinations = totalCombinations - invalidCombinations;
		if (validCombinations < 0) validCombinations = 0;
	} else {
		validCombinations = 1.0;
		for(unsigned int i=0; i<n_reactants; i++) {
			if(i!=DORreactantIndex) {
				validCombinations*=(double)getCorrectedReactantCount(i);
			} else {
				validCombinations *= countsOncePerComplex(i)
						? perComplexRateFactorSum(reactantTree)
						: reactantTree->getRateFactorSum();
			}
		}
		validCombinations *= siblingComplexScaleFactor(DORreactantIndex);
	}

	return validCombinations * baseRate;
}

void DORRxnClass::pickRuleMonkeyMappingSets(double random_A_number) const
{
	auto pickNonDorAndDor = [&]() {
		double rateFactorMultiplier = baseRate;
		for(unsigned int i=0; i<n_reactants; i++) {
			if(i!=(unsigned)DORreactantIndex) {
				if ( isPopulationType[i] ) {
					reactantLists[i]->pickRandomFromPopulation(mappingSet[i], system->getMappingRNG());
				} else if ( nonlinearCountsOncePerComplex(i) ) {
					pickRandomPerComplex(reactantLists[i], mappingSet[i], system->getMappingRNG());
				} else {
					reactantLists[i]->pickRandom(mappingSet[i], system->getMappingRNG());
				}
				rateFactorMultiplier *= countsOncePerComplex(i)
						? countSelfDistinctComplexes(i)
						: getCorrectedReactantCount(i);
			}
		}

		double rval = random_A_number;
		if (rval < 0) rval = system->getRNG().random(this->a);
		if (countsOncePerComplex(DORreactantIndex)) {
			const double target = (rateFactorMultiplier > 0.0) ? (rval / rateFactorMultiplier) : 0.0;
			pickPerComplexFromTree(reactantTree, mappingSet[DORreactantIndex], target);
		} else {
			reactantTree->pickReactantFromValue(mappingSet[DORreactantIndex], rval, rateFactorMultiplier);
		}
	};

	if (n_reactants != 2 || totalRateFlag) {
		pickNonDorAndDor();
		return;
	}

	// For molecularity=2, find a valid pair (no null events) over representatives
	static thread_local vector<MappingSet*> reps0, reps1;
	static thread_local vector<int> idx0, idx1;
	if (0 == DORreactantIndex)
		collectReactantRepresentatives(reactantTree, countsOncePerComplex(0), reps0, &idx0);
	else
		collectReactantRepresentatives(reactantLists[0], countsOncePerComplex(0), reps0, &idx0);
	if (1 == DORreactantIndex)
		collectReactantRepresentatives(reactantTree, countsOncePerComplex(1), reps1, &idx1);
	else
		collectReactantRepresentatives(reactantLists[1], countsOncePerComplex(1), reps1, &idx1);

	validPairsBuffer.clear();
	validWeightsBuffer.clear();
	double totalWeight = 0.0;

	for (size_t i = 0; i < reps0.size(); ++i) {
		msPairBuffer[0] = reps0[i];
		for (size_t j = 0; j < reps1.size(); ++j) {
			msPairBuffer[1] = reps1[j];

			if (transformationSet->checkMolecularity(msPairBuffer)) {
				validPairsBuffer.push_back(make_pair(static_cast<int>(i), static_cast<int>(j)));
				double weight = 1.0;
				if (0 == DORreactantIndex) {
					weight = reactantTree->getRateFactor(idx0[i]);
				} else if (1 == DORreactantIndex) {
					weight = reactantTree->getRateFactor(idx1[j]);
				}
				validWeightsBuffer.push_back(weight);
				totalWeight += weight;
			}
		}
	}

	if (validPairsBuffer.empty() || totalWeight <= 0) {
		pickNonDorAndDor();
		return;
	}

	// Select a valid pair weighted by the DOR tree factors. Never select a
	// zero-weight pair even on RNG underflow or floating-point rounding.
	double randNum = system->getRNG().random(totalWeight);
	double cumulative = 0.0;
	int selectedIndex = -1;
	int lastPositiveIndex = -1;
	for (size_t k = 0; k < validPairsBuffer.size(); ++k) {
		const double w = validWeightsBuffer[k];
		if (!(w > 0.0)) continue;
		lastPositiveIndex = static_cast<int>(k);
		cumulative += w;
		if (randNum <= cumulative) {
			selectedIndex = static_cast<int>(k);
			break;
		}
	}
	if (selectedIndex < 0) {
		selectedIndex = lastPositiveIndex >= 0
			? lastPositiveIndex
			: static_cast<int>(validPairsBuffer.size()) - 1;
	}

	int i = validPairsBuffer[selectedIndex].first;
	int j = validPairsBuffer[selectedIndex].second;

	mappingSet[0] = reps0[static_cast<size_t>(i)];
	mappingSet[1] = reps1[static_cast<size_t>(j)];
}


void DORRxnClass::pickMappingSets(double randNumber) const
{
	if (useRuleMonkey) {
		pickRuleMonkeyMappingSets(randNumber);
		return;
	}
	double rateFactorMultiplier = baseRate;
	for(unsigned int i=0; i<n_reactants; i++) {
		if(i!=(unsigned)DORreactantIndex) {
			if ( isPopulationType[i] ) {
				reactantLists[i]->pickRandomFromPopulation(mappingSet[i], system->getMappingRNG());
			} else if ( nonlinearCountsOncePerComplex(i) ) {
				pickRandomPerComplex(reactantLists[i], mappingSet[i], system->getMappingRNG());
			} else {
				reactantLists[i]->pickRandom(mappingSet[i], system->getMappingRNG());
			}
			rateFactorMultiplier *= countsOncePerComplex(i)
					? countSelfDistinctComplexes(i)
					: getCorrectedReactantCount(i);
		}
	}

	if(randNumber<0) randNumber = system->getRNG().random(this->a);
	if (countsOncePerComplex(DORreactantIndex)) {
		const double target = (rateFactorMultiplier > 0.0) ? (randNumber / rateFactorMultiplier) : 0.0;
		pickPerComplexFromTree(reactantTree, mappingSet[DORreactantIndex], target);
	} else {
		reactantTree->pickReactantFromValue(mappingSet[DORreactantIndex], randNumber, rateFactorMultiplier);
	}
}

void DORRxnClass::notifyRateFactorChange(Molecule * m, int reactantIndex, int rxnListIndex) {
	if(reactantIndex==DORreactantIndex) {
		double newValue = evaluateLocalFunctions(reactantTree->getMappingSet(rxnListIndex));
		reactantTree->updateValue(rxnListIndex,newValue);
	} else {
		cout<<"Internal Error in DORRxnClass::notifyRateFactorChange!!  : trying to change a rate\n";
		cout<<"factor of a non-DOR reactant.  That means this function was called in error!\n";
		throw std::runtime_error("NFsim runtime error in NFreactions/reactions/DORreaction.cpp:959");
	}
}


void DORRxnClass::printDetails() const
{
	cout<<"DORRxnClass: " << name <<"  ( baseRate="<<baseRate<<",  a="<<a<<", fired="<<fireCounter<<" times )"<<endl;
	for(unsigned int r=0; r<n_reactants; r++)
	{
		if(r!=(unsigned)DORreactantIndex) {
			cout<<"      -|"<< this->getReactantCount(r)<<" mappings|\t";
			cout<<this->reactantTemplates[r]->getPatternString()<<"\n";
		} else {

			cout<<"      -(DOR) |"<< this->getReactantCount(r)<<" mappings|\t";
			cout<<this->reactantTemplates[r]->getPatternString()<<"\n";
			cout<<"             (rateFactorSum="<<reactantTree->getRateFactorSum();
			cout<<")."<<endl;
		    //reactantTree->printDetails();
		}
	}

	//this->printFullDetails();

	if(n_reactants==0)
		cout<<"      >No Reactants: so this rule either creates new species or does nothing."<<endl;
}








/*
 * Compact Arrhenius energy reactions
 */

EnergyRxnClass::EnergyRxnClass(
		string name,
		double baseRate,
		string baseRateName,
		TransformationSet *transformationSet,
		int dorReactantIndex,
		const EnergyBindingContext &context,
		double phi,
		double RT,
		bool isForward,
		System *s) :
	DORRxnClass(name,baseRate,baseRateName,transformationSet,dorReactantIndex,
					 s,1,1,false),
	conditionalTerms(context.conditionalTerms),
	basePatternIndices(context.basePatternIndices),
	requiresPartnerCheck(false),
	conditionalComponentMasks(),
	componentMaskFastPath(true),
	simpleMembership(false),
	compactFactorizedPropensity(false),
	compactForwardPartnerPropensity(false),
	compactReversePropensity(false),
	preFireBindingFastPath(false),
	reactionCenterComponentIndex(-1),
	partnerComponentIndex(-1),
	partnerMoleculeType(0),
	partnerPool(0),
	compactPartnerMappingSet(0),
	compactRateFactor(0.0),
	baseEnergy(context.baseEnergy),
	phi(phi),
	RT(RT),
	isForward(isForward),
	barrierEnergy(0.0),
	weightedDependencyMask(0),
	dependencyMaskValid(true),
	singleConditionalTermFastPath(false),
	baseEnergyRateFactor(0.0),
	conditionedEnergyRateFactor(0.0),
	multiConditionalTermFastPath(false),
	conditionalRateFactors(),
	minimumConditionalBits(0)
{
	/* The compact input path currently supplies contexts on the first
	 * reaction-center molecule. Its mapping is the first mapping in both the
	 * forward two-reactant rule and the reverse connected rule. */
	if (dorReactantIndex != 0 || context.conditions.empty()) {
		cerr << "Invalid compact energy reaction context for " << name << endl;
		throw std::runtime_error("NFsim runtime error in NFreactions/reactions/DORreaction.cpp:1047");
	}

	MoleculeType *weightedType = reactantTemplates[dorReactantIndex]->getMoleculeType();
	if (weightedType->getName() != context.conditions.front().molType) {
		cerr << "Compact energy reaction weighted template does not match its "
		     << "context molecule type for " << name << endl;
		throw std::runtime_error("NFsim runtime error in NFreactions/reactions/DORreaction.cpp:1054");
	}
	for (const auto &condition : context.conditions) {
		if (condition.reactantIdx != 0) {
			cerr << "Compact energy reaction context is not on reactant 0 for "
			     << name << endl;
			throw std::runtime_error("NFsim runtime error in NFreactions/reactions/DORreaction.cpp:1060");
		}
		if (weightedType->isEquivalentComponent(condition.compName)) {
			throw std::runtime_error(
				"Compact EnergyRxnClass cannot bind unexpanded equivalent component '" +
				condition.compName + "' on " + weightedType->getName() + " for " + name);
		}
		int componentIndex = weightedType->getCompIndexFromName(condition.compName);
		if (componentIndex < 0) {
			cerr << "Compact energy reaction context component is not present in "
			     << weightedType->getName() << ": " << condition.compName << endl;
			throw std::runtime_error("NFsim runtime error in NFreactions/reactions/DORreaction.cpp:1066");
		}
		conditionComponentIndices.push_back(componentIndex);
		MoleculeType *expectedPartnerMT = 0;
		int expectedPartnerCompIdx = -1;
		if (!condition.partnerType.empty() && system != 0) {
			expectedPartnerMT = system->getMoleculeTypeByName(condition.partnerType);
			if (expectedPartnerMT != 0 && !condition.partnerComp.empty() &&
					!expectedPartnerMT->isEquivalentComponent(condition.partnerComp)) {
				expectedPartnerCompIdx = expectedPartnerMT->getCompIndexFromName(condition.partnerComp);
			}
			if (expectedPartnerMT != 0) requiresPartnerCheck = true;
		}
		conditionPartnerTypes.push_back(expectedPartnerMT);
		conditionPartnerCompIndices.push_back(expectedPartnerCompIdx);
	}
	for (unsigned int ti = 0; ti < conditionalTerms.size(); ++ti) {
		std::uint64_t componentMask = 0;
		for (unsigned int ci = 0; ci < conditionComponentIndices.size(); ++ci) {
			if ((conditionalTerms[ti].conditionMask &
					(std::uint64_t(1) << ci)) == 0)
				continue;
			int componentIndex = conditionComponentIndices[ci];
			if (componentIndex < 0 || componentIndex >= 64) {
				componentMaskFastPath = false;
				break;
			}
			componentMask |=
					(std::uint64_t(1) << static_cast<unsigned int>(componentIndex));
		}
		conditionalComponentMasks.push_back(componentMask);
	}
	if (componentMaskFastPath && !conditionalComponentMasks.empty()) {
		minimumConditionalBits = 64;
		for (vector<std::uint64_t>::const_iterator it =
				conditionalComponentMasks.begin();
				it != conditionalComponentMasks.end(); ++it) {
			std::uint64_t mask = *it;
			unsigned int bits = 0;
			while (mask != 0) {
				mask &= (mask - 1);
				++bits;
			}
			if (bits < minimumConditionalBits)
				minimumConditionalBits = bits;
		}
		if (minimumConditionalBits == 64)
			minimumConditionalBits = 0;
	}

	/* Simple factorized binding contexts have one reaction-center constraint on
	 * the weighted molecule and one empty-site constraint on an ordinary partner.
	 * They can share a compact partner pool while all other contexts retain the
	 * ordinary DOR lists. */
	if (transformationSet->getNumOfTransformations(0) > 0) {
		Transformation *center = transformationSet->getTransformation(0, 0);
		reactionCenterComponentIndex = center->getComponentIndex();
		if (isForward && n_reactants == 2 &&
				transformationSet->getNumOfTransformations(1) == 1 &&
				center->getType() == TransformationFactory::BINDING) {
			Transformation *partner = transformationSet->getTransformation(1, 0);
			partnerComponentIndex = partner->getComponentIndex();
			partnerMoleculeType = reactantTemplates[1]->getMoleculeType();
			simpleMembership =
					partner->getType() == TransformationFactory::EMPTY &&
					!partnerMoleculeType->isPopulationType() &&
					reactantTemplates[0]->getCompartment() == 0 &&
					reactantTemplates[1]->getCompartment() == 0 &&
					reactantTemplates[0]->getN_symComps() == 0 &&
					reactantTemplates[0]->getN_connectedTo() == 0 &&
					reactantTemplates[1]->getN_symComps() == 0 &&
					reactantTemplates[1]->getN_connectedTo() == 0;
		} else if (!isForward && n_reactants == 1 &&
				transformationSet->getNumOfTransformations(0) == 2 &&
				center->getType() == TransformationFactory::UNBINDING) {
			Transformation *partner = transformationSet->getTransformation(0, 1);
			partnerComponentIndex = partner->getComponentIndex();
			TemplateMolecule *partnerTemplate = partner->getTemplateMolecule();
			partnerMoleculeType = partnerTemplate->getMoleculeType();
			simpleMembership =
					partner->getType() == TransformationFactory::EMPTY &&
					reactantTemplates[0]->getCompartment() == 0 &&
					partnerTemplate->getCompartment() == 0 &&
					reactantTemplates[0]->getN_symComps() == 0 &&
					reactantTemplates[0]->getN_connectedTo() == 0 &&
					partnerTemplate->getN_symComps() == 0 &&
					partnerTemplate->getN_connectedTo() == 0;
		}
	}
	preFireBindingFastPath = simpleMembership && isForward &&
		n_reactants == 2 &&
		transformationSet->getNumOfTransformations(0) == 1 &&
		transformationSet->getNumOfTransformations(1) == 1;

	if (simpleMembership && isForward && n_reactants == 2) {
		partnerPool = partnerMoleculeType->getOrCreateCompactPartnerPool(
				partnerComponentIndex);
		compactPartnerMappingSet = transformationSet->generateBlankMappingSet(1, 0);
	}
	compactFactorizedPropensity = simpleMembership &&
			!matchOncePerReactant[DORreactantIndex];
	compactForwardPartnerPropensity = compactFactorizedPropensity &&
			isForward && n_reactants == 2 && DORreactantIndex == 0 &&
			partnerPool != 0 && !matchOncePerReactant[1];
	compactReversePropensity = compactFactorizedPropensity &&
			!isForward && n_reactants == 1 && DORreactantIndex == 0;
	if (simpleMembership) {
		if (reactionCenterComponentIndex < 0 ||
				reactionCenterComponentIndex >= 64) {
			dependencyMaskValid = false;
		} else {
			weightedDependencyMask |=
					(std::uint64_t(1) << reactionCenterComponentIndex);
		}
		for (vector<int>::const_iterator it = conditionComponentIndices.begin();
				it != conditionComponentIndices.end(); ++it) {
			if (*it < 0 || *it >= 64) {
				dependencyMaskValid = false;
			} else {
				weightedDependencyMask |=
					(std::uint64_t(1) << static_cast<unsigned int>(*it));
			}
		}
	}

	if (!simpleMembership && n_reactants > 1 && reactantLists[1] == 0) {
		/* Unsupported contexts still need the ordinary partner list because the
		 * compact path is deliberately conservative. */
		reactantLists[1] = new ReactantList(1, transformationSet, 25, this->system);
	}

	rebuildFactorCache();
}

void EnergyRxnClass::rebuildFactorCache()
{
	singleConditionalTermFastPath = false;
	multiConditionalTermFastPath = false;
	conditionalRateFactors.clear();
	if (componentMaskFastPath && conditionalTerms.size() == 1) {
		double energyCoefficient = isForward ? phi : (phi - 1.0);
		baseEnergyRateFactor = std::exp(
				-(energyCoefficient * baseEnergy) / RT);
		conditionedEnergyRateFactor = std::exp(
				-(energyCoefficient *
					(baseEnergy + conditionalTerms[0].energyValue)) / RT);
		singleConditionalTermFastPath = true;
	} else if (componentMaskFastPath && conditionalTerms.size() > 1 &&
			conditionalTerms.size() <= 8) {
		double energyCoefficient = isForward ? phi : (phi - 1.0);
		unsigned int combinationCount =
				1u << static_cast<unsigned int>(conditionalTerms.size());
		conditionalRateFactors.resize(combinationCount);
		for (unsigned int combination = 0;
				combination < combinationCount; ++combination) {
			double deltaG = baseEnergy;
			for (unsigned int ti = 0; ti < conditionalTerms.size(); ++ti) {
				if (combination & (1u << ti))
					deltaG += conditionalTerms[ti].energyValue;
			}
			conditionalRateFactors[combination] = std::exp(
					-(energyCoefficient * deltaG) / RT);
		}
		multiConditionalTermFastPath = true;
	}
}

void EnergyRxnClass::setLiveEnergyExpressions(
		std::function<double()> phiExprFn,
		std::function<double()> ea0ExprFn,
		double barrierVal,
		double ea0Val,
		std::function<double(EnergyFunction*)> barrierExprFn)
{
	phiExpression = std::move(phiExprFn);
	ea0Expression = std::move(ea0ExprFn);
	barrierEnergy = barrierVal;
	staticEa0 = ea0Val;
	barrierExpression = std::move(barrierExprFn);
}

void EnergyRxnClass::resetBaseRateFromSystemParamter()
{
	bool changed = false;
	if (phiExpression) {
		const double newPhi = phiExpression();
		if (!std::isfinite(newPhi)) {
			throw std::runtime_error("NFsim Arrhenius phi must remain finite: " + name);
		}
		phi = newPhi;
		changed = true;
	}
	EnergyFunction *ef = (system != 0) ? system->getEnergyFunction() : 0;
	if (ef != 0 && barrierExpression) {
		const double newBarrier = barrierExpression(ef);
		if (!std::isfinite(newBarrier)) {
			throw std::runtime_error("NFsim Arrhenius barrier must remain finite: " + name);
		}
		if (newBarrier != barrierEnergy) {
			barrierEnergy = newBarrier;
			changed = true;
		}
	}
	if (ea0Expression || barrierExpression) {
		const double newEa0 = ea0Expression ? ea0Expression() : staticEa0;
		if (!std::isfinite(newEa0)) {
			throw std::runtime_error("NFsim Arrhenius activation energy must remain finite: " + name);
		}
		double updatedBaseRate = std::exp(-(newEa0 + barrierEnergy) / RT);
		if (!this->totalRateFlag) {
			if (transformationSet->usingSymmetryFactor()) {
				updatedBaseRate *= transformationSet->getSymmetryFactor();
			} else if (isDimerStyle) {
				updatedBaseRate *= 0.5;
			}
		}
		if (reactantVolumeScaling && n_reactants > 0) {
			reactantUnscaledBaseRate = updatedBaseRate;
			updatedBaseRate *= reactantVolumeConversionFactor;
		}
		if (!std::isfinite(updatedBaseRate) || updatedBaseRate < 0.0) {
			throw std::runtime_error("NFsim Arrhenius base rate must remain finite and nonnegative: " + name);
		}
		this->baseRate = updatedBaseRate;
		changed = true;
	}
	if (ef != 0) {
		if (!basePatternIndices.empty()) {
			double newBaseG = 0.0;
			for (int pi : basePatternIndices) {
				if (pi >= 0 && pi < ef->getNumPatterns()) {
					newBaseG += ef->getPattern(pi).energyValue;
				}
			}
			baseEnergy = newBaseG;
			changed = true;
		}
		for (auto &term : conditionalTerms) {
			if (term.sourcePatternIndex >= 0 && term.sourcePatternIndex < ef->getNumPatterns()) {
				term.energyValue = ef->getPattern(term.sourcePatternIndex).energyValue;
				changed = true;
			}
		}
	}
	if (changed) {
		rebuildFactorCache();
		for (int i = 0; i < reactantTree->size(); ++i) {
			MappingSet *ms = reactantTree->getMappingSetByIndex(static_cast<unsigned int>(i));
			if (ms == 0) continue;
			reactantTree->updateValue(ms->getId(), evaluateLocalFunctions(ms));
		}
		if (compactFactorizedPropensity) {
			refreshCompactRateFactor();
		}
		update_a();
	} else {
		ReactionClass::resetBaseRateFromSystemParamter();
	}
}

bool EnergyRxnClass::conditionMatchesMolecule(Molecule *weightedMolecule, unsigned int ci) const
{
	const int compIdx = conditionComponentIndices[ci];
	if (!weightedMolecule->isBindingSiteBonded(compIdx)) return false;
	if (ci < conditionPartnerTypes.size() && conditionPartnerTypes[ci] != 0) {
		Molecule *partner = weightedMolecule->getBondedMolecule(compIdx);
		if (partner == 0 || partner->getMoleculeType() != conditionPartnerTypes[ci])
			return false;
		if (ci < conditionPartnerCompIndices.size() && conditionPartnerCompIndices[ci] >= 0 &&
				weightedMolecule->getBondedMoleculeBindingSiteIndex(compIdx) != conditionPartnerCompIndices[ci])
			return false;
	}
	return true;
}

EnergyRxnClass::~EnergyRxnClass()
{
	delete compactPartnerMappingSet;
	compactPartnerMappingSet = 0;
}

void EnergyRxnClass::refreshCompactRateFactor()
{
	if (compactFactorizedPropensity)
		compactRateFactor = reactantTree->getRateFactorSum();
}

bool EnergyRxnClass::getIncrementalMembershipChange(
		IncrementalMembershipChange &change) const
{
	if (!simpleMembership)
		return false;
	change.moleculeType1 = reactantTemplates[0]->getMoleculeType();
	change.componentIndex1 = reactionCenterComponentIndex;
	change.isBoundAfter1 = isForward;
	change.moleculeType2 = partnerMoleculeType;
	change.componentIndex2 = partnerComponentIndex;
	change.isBoundAfter2 = isForward;
	return true;
}

bool EnergyRxnClass::getCompactMembershipIndexInfo(
		unsigned int reactantPos,
		int &reactionCenterComponent,
		std::uint64_t &contextComponentMask,
		unsigned int &minimumContextComponents) const
{
	if (!simpleMembership ||
			reactantPos != static_cast<unsigned int>(DORreactantIndex) ||
			!componentMaskFastPath || reactionCenterComponentIndex < 0)
		return false;
	contextComponentMask = 0;
	for (vector<int>::const_iterator it = conditionComponentIndices.begin();
			it != conditionComponentIndices.end(); ++it) {
		if (*it < 0 || *it >= 64)
			return false;
		contextComponentMask |=
				(std::uint64_t(1) << static_cast<unsigned int>(*it));
	}
	minimumContextComponents = minimumConditionalBits;
	reactionCenterComponent = reactionCenterComponentIndex;
	return true;
}

bool EnergyRxnClass::dependsOnEndpoint(
		MoleculeType *targetMoleculeType,
		MoleculeType *changedMoleculeType,
		int changedComponentIndex) const
{
	MoleculeType *weightedType = reactantTemplates[0]->getMoleculeType();
	if (targetMoleculeType == weightedType &&
			changedMoleculeType == weightedType) {
		if (dependencyMaskValid && changedComponentIndex >= 0 &&
				changedComponentIndex < 64) {
			return (weightedDependencyMask &
					(std::uint64_t(1) << changedComponentIndex)) != 0;
		}
		if (changedComponentIndex == reactionCenterComponentIndex)
			return true;
		for (vector<int>::const_iterator it = conditionComponentIndices.begin();
				it != conditionComponentIndices.end(); ++it) {
			if (changedComponentIndex == *it)
				return true;
		}
	}

	return targetMoleculeType == partnerMoleculeType &&
			changedMoleculeType == partnerMoleculeType &&
			changedComponentIndex == partnerComponentIndex;
}

bool EnergyRxnClass::shouldUpdateMembership(
		Molecule *m, ReactionClass *firedReaction, bool directProduct) const
{
	if (!simpleMembership || firedReaction == 0 ||
			!firedReaction->usesIncrementalMembership())
		return true;

	IncrementalMembershipChange firedChange;
	if (!firedReaction->getIncrementalMembershipChange(firedChange))
		return true;
	if (!directProduct)
		return false;

	MoleculeType *targetMoleculeType = m->getMoleculeType();
	if (dependsOnEndpoint(targetMoleculeType, firedChange.moleculeType1,
			firedChange.componentIndex1))
		return true;
	if (dependsOnEndpoint(targetMoleculeType, firedChange.moleculeType2,
			firedChange.componentIndex2))
		return true;
	return false;
}

bool EnergyRxnClass::shouldUpdateMembershipForChange(
		Molecule *m, const IncrementalMembershipChange &change) const
{
	if (!simpleMembership || m == 0)
		return true;

	MoleculeType *targetMoleculeType = m->getMoleculeType();
	if (targetMoleculeType == partnerMoleculeType &&
			change.moleculeType2 == partnerMoleculeType &&
			change.componentIndex2 == partnerComponentIndex)
		return true;

	MoleculeType *weightedType = reactantTemplates[0]->getMoleculeType();
	if (targetMoleculeType != weightedType ||
			change.moleculeType1 != weightedType)
		return false;

	if (change.componentIndex1 == reactionCenterComponentIndex)
		return true;
	if (change.componentIndex1 < 0 || change.componentIndex1 >= 64)
		return true;
	std::uint64_t changedBit =
			(std::uint64_t(1) << change.componentIndex1);
	if (dependencyMaskValid &&
			(weightedDependencyMask & changedBit) == 0)
		return false;
	if (!componentMaskFastPath) {
		for (vector<int>::const_iterator it = conditionComponentIndices.begin();
				it != conditionComponentIndices.end(); ++it) {
			if (*it == change.componentIndex1)
				return true;
		}
		return false;
	}

	std::uint64_t newMask = m->getBoundComponentMask();
	bool observedBound = (newMask & changedBit) != 0;
	if (observedBound != change.isBoundAfter1)
		return true;
	std::uint64_t oldMask = change.isBoundAfter1
			? (newMask & ~changedBit) : (newMask | changedBit);
	for (vector<std::uint64_t>::const_iterator it =
			conditionalComponentMasks.begin();
			it != conditionalComponentMasks.end(); ++it) {
		std::uint64_t requiredMask = *it;
		bool wasSatisfied = (oldMask & requiredMask) == requiredMask;
		bool isSatisfied = (newMask & requiredMask) == requiredMask;
		if (wasSatisfied != isSatisfied)
			return true;
	}
	return false;
}

bool EnergyRxnClass::canSkipIndirectMembership(
		ReactionClass *firedReaction) const
{
	if (!simpleMembership || firedReaction == 0 ||
			!firedReaction->usesIncrementalMembership())
		return false;
	const EnergyRxnClass *firedEnergy =
		dynamic_cast<const EnergyRxnClass *>(firedReaction);
	return firedEnergy != 0 && firedEnergy->simpleMembership;
}

bool EnergyRxnClass::canUseDirectProductList() const
{
	if (!simpleMembership || system == 0 || onTheFlyObservables ||
			transformationSet->getNumOfAddMoleculeTransforms() != 0)
		return false;

	/* The direct list omits the rest of every affected complex.  Require every
	 * molecule type to prove that indirect membership refresh is unnecessary,
	 * and reject any type-II dependency that would need the omitted molecules. */
	for (int i = 0; i < system->getNumOfMoleculeTypes(); ++i) {
		MoleculeType *moleculeType = system->getMoleculeType(i);
		if (moleculeType->getNumOfTypeIIFunctions() > 0 ||
				!moleculeType->canSkipIndirectMembership(
					const_cast<EnergyRxnClass *>(this)))
			return false;
	}
	return true;
}

bool EnergyRxnClass::checkPreFireConditions(
		MappingSet **mappingSets) const
{
	/* The compact forward constructor creates one binding transformation on
	 * reactant 0 and one empty partner mapping on reactant 1.  If either site
	 * became occupied after membership was indexed, the transformation would
	 * reject the event later; reject it here before the generic fire pipeline. */
	if (!preFireBindingFastPath ||
			mappingSets == 0 || mappingSets[0] == 0 || mappingSets[1] == 0)
		return true;
	Mapping *weightedMapping = mappingSets[0]->get(0);
	Mapping *partnerMapping = mappingSets[1]->get(0);
	if (weightedMapping == 0 || partnerMapping == 0)
		return true;
	Molecule *weightedMolecule = weightedMapping->getMolecule();
	Molecule *partnerMolecule = partnerMapping->getMolecule();
	if (weightedMolecule == 0 || partnerMolecule == 0)
		return true;
	if (reactionCenterComponentIndex >= 0 &&
			reactionCenterComponentIndex < 64 && partnerComponentIndex >= 0 &&
			partnerComponentIndex < 64) {
		std::uint64_t weightedBit =
				(std::uint64_t(1) << reactionCenterComponentIndex);
		std::uint64_t partnerBit =
				(std::uint64_t(1) << partnerComponentIndex);
		return (weightedMolecule->getBoundComponentMask() & weightedBit) == 0 &&
				(partnerMolecule->getBoundComponentMask() & partnerBit) == 0;
	}
	return !weightedMolecule->isBindingSiteBonded(weightedMapping->getIndex()) &&
			!partnerMolecule->isBindingSiteBonded(partnerMapping->getIndex());
}

bool EnergyRxnClass::refreshCompactPartnerPool(
		Molecule *m, unsigned int reactantPos)
{
	if (!simpleMembership || !isForward || reactantPos != 1 ||
			m == 0 || partnerPool == 0)
		return false;
	return partnerPool->refresh(m,
			static_cast<unsigned int>(m->getMolListId()),
			m->isBindingSiteOpen(partnerComponentIndex));
}

bool EnergyRxnClass::tryToAddAndReportChange(
		Molecule *m, unsigned int reactantPos)
{
	if (!simpleMembership) {
		tryToAdd(m, reactantPos);
		return true;
	}
	return tryToAddCompact(m, reactantPos, -1);
}

bool EnergyRxnClass::tryToAddWithIndex(
		Molecule *m, unsigned int reactantPos, int rxnIndex)
{
	if (!simpleMembership)
		return DORRxnClass::tryToAdd(m, reactantPos);
	return tryToAddCompact(m, reactantPos, rxnIndex);
}

bool EnergyRxnClass::tryToAddAndReportChangeWithIndex(
		Molecule *m, unsigned int reactantPos, int rxnIndex)
{
	if (!simpleMembership) {
		tryToAdd(m, reactantPos);
		return true;
	}
	return tryToAddCompact(m, reactantPos, rxnIndex);
}

bool EnergyRxnClass::tryToAdd(Molecule *m, unsigned int reactantPos)
{
	if (!simpleMembership)
		return DORRxnClass::tryToAdd(m, reactantPos);
	return tryToAddCompact(m, reactantPos, -1);
}

bool EnergyRxnClass::tryToAddCompact(
		Molecule *m, unsigned int reactantPos, int rxnIndex)
{
	/* The unweighted ligand side of a compact forward rule has exactly one
	 * empty-site constraint.  All simple rules for the same endpoint share this
	 * pool, so only the first membership change needs to mutate storage. */
	if (isForward && reactantPos == 1) {
		refreshCompactPartnerPool(m, reactantPos);
		return true;
	}

	if (reactantPos != static_cast<unsigned int>(DORreactantIndex)) {
		DORRxnClass::tryToAdd(m, reactantPos);
		return true;
	}

	if (rxnIndex < 0)
		rxnIndex = m->getMoleculeType()->getRxnIndex(this, reactantPos);
	Molecule *partnerMolecule = 0;
	bool matches = false;
	if (isForward) {
		matches = m->isBindingSiteOpen(reactionCenterComponentIndex);
	} else if (m->isBindingSiteBonded(reactionCenterComponentIndex)) {
		partnerMolecule = m->getBondedMolecule(reactionCenterComponentIndex);
		matches = partnerMolecule != 0 &&
				partnerMolecule->getMoleculeType() == partnerMoleculeType &&
				m->getBondedMoleculeBindingSiteIndex(reactionCenterComponentIndex) ==
					partnerComponentIndex;
	}
	if (!matches) {
		bool changed = m->getRxnListMappingId(rxnIndex) >= 0;
		while (m->getRxnListMappingId(rxnIndex) >= 0) {
			int mappingId = m->getRxnListMappingId(rxnIndex);
			m->deleteRxnListMappingId(rxnIndex, mappingId);
			reactantTree->removeMappingSet(mappingId);
		}
		if (changed)
			refreshCompactRateFactor();
		return changed;
	}

	/* Keep the source algorithm's local-index behavior while reusing the
	 * molecule's compact membership storage. */
	const MappingIdSet& existingMappings = m->getRxnListMappingSet(rxnIndex);
	if (!existingMappings.empty()) {
		/* A simple compact energy rule has at most one mapping for its weighted
		 * molecule.  Keep the common refresh on the existing tree node and avoid
		 * the iterator/setup work used by the general multi-mapping path. */
		if (existingMappings.size() == 1) {
			int mappingId = *existingMappings.begin();
			MappingSet *mappingSet = reactantTree->getMappingSet(mappingId);
			if (mappingSet != 0 && mappingSet->get(0) != 0 &&
					mappingSet->get(0)->getMolecule() == m) {
				bool mappingChanged = false;
				if (!isForward) {
					mappingChanged = mappingSet->get(1)->getMolecule() !=
							partnerMolecule;
					if (mappingChanged)
						mappingSet->set(1, partnerMolecule);
				}
				bool rateChanged = reactantTree->updateValue(
						mappingId, evaluateLocalFunctions(mappingSet));
				refreshCompactRateFactor();
				return mappingChanged || rateChanged;
			}
		}
		bool changed = false;
		for (MappingIdSet::const_iterator it = existingMappings.begin();
				it != existingMappings.end(); ++it) {
			MappingSet *mappingSet = reactantTree->getMappingSet(*it);
			if (mappingSet->get(0)->getMolecule() != m)
				changed = true;
			mappingSet->set(0, m);
			if (!isForward) {
				if (mappingSet->get(1)->getMolecule() != partnerMolecule)
					changed = true;
				mappingSet->set(1, partnerMolecule);
			}
			if (reactantTree->updateValue(
						*it, evaluateLocalFunctions(mappingSet)))
				changed = true;
		}
		refreshCompactRateFactor();
		return changed;
	}

	MappingSet *mappingSet = reactantTree->pushNextAvailableMappingSet();
	mappingSet->set(0, m);
	if (!isForward)
		mappingSet->set(1, partnerMolecule);
	reactantTree->confirmPush(
				mappingSet->getId(), evaluateLocalFunctions(mappingSet));
	m->setRxnListMappingId(rxnIndex, mappingSet->getId());
	refreshCompactRateFactor();
	return true;
}

void EnergyRxnClass::notifyRateFactorChange(
		Molecule *m, int reactantIndex, int rxnListIndex)
{
	DORRxnClass::notifyRateFactorChange(m, reactantIndex, rxnListIndex);
	refreshCompactRateFactor();
}

void EnergyRxnClass::remove(Molecule *m, unsigned int reactantPos)
{
	if (simpleMembership && isForward && reactantPos == 1) {
		if (partnerPool != 0)
			partnerPool->remove(m,
					static_cast<unsigned int>(m->getMolListId()));
		return;
	}
	DORRxnClass::remove(m, reactantPos);
	if (compactFactorizedPropensity)
		refreshCompactRateFactor();
}

double EnergyRxnClass::update_a()
{
	if (compactFactorizedPropensity && !useRuleMonkey) {
		if (compactForwardPartnerPropensity) {
			a = baseRate * compactRateFactor *
					static_cast<double>(partnerPool->size());
			return a;
		}
		if (compactReversePropensity) {
			a = baseRate * compactRateFactor;
			return a;
		}
	}
	return DORRxnClass::update_a();
}

double EnergyRxnClass::get_a() const
{
	if (compactForwardPartnerPropensity && !useRuleMonkey && partnerPool != 0)
		return baseRate * compactRateFactor *
				static_cast<double>(partnerPool->size());
	return ReactionClass::get_a();
}

double EnergyRxnClass::getCompactPartnerPoolCoefficient() const
{
	if (compactForwardPartnerPropensity && !useRuleMonkey)
		return baseRate * compactRateFactor;
	return 0.0;
}

double EnergyRxnClass::update_a_for_compact_partner_pool(int poolSize)
{
	if (compactForwardPartnerPropensity && !useRuleMonkey && partnerPool != 0) {
		a = getCompactPartnerPoolCoefficient() *
				static_cast<double>(poolSize);
		return a;
	}
	return update_a();
}

int EnergyRxnClass::getReactantCount(unsigned int reactantIndex) const
{
	if (simpleMembership && isForward && reactantIndex == 1)
		return partnerPool == 0 ? 0 : partnerPool->size();
	return DORRxnClass::getReactantCount(reactantIndex);
}

int EnergyRxnClass::getCorrectedReactantCount(unsigned int reactantIndex) const
{
	if (simpleMembership && isForward && reactantIndex == 1)
		return partnerPool == 0 ? 0 : partnerPool->size();
	return DORRxnClass::getCorrectedReactantCount(reactantIndex);
}

void EnergyRxnClass::pickMappingSets(double random_A_number) const
{
	if (!(simpleMembership && isForward && n_reactants == 2 &&
			DORreactantIndex == 0 && partnerPool != 0)) {
		DORRxnClass::pickMappingSets(random_A_number);
		return;
	}

	int partnerCount = partnerPool->size();
	if (partnerCount == 0) return;
    int partnerIndex = system->getMappingRNG().random_int(0,
			static_cast<unsigned long>(partnerCount));
	compactPartnerMappingSet->set(0,
			partnerPool->getByIndex(static_cast<unsigned int>(partnerIndex)));
	mappingSet[1] = compactPartnerMappingSet;

	double rateFactorMultiplier = baseRate * static_cast<double>(partnerCount);
	if (random_A_number < 0)
		random_A_number = system->getRNG().random(this->a);
	reactantTree->pickReactantFromValue(
			mappingSet[DORreactantIndex], random_A_number,
			rateFactorMultiplier);
}

double EnergyRxnClass::evaluateLocalFunctions(MappingSet *ms)
{
	if (ms == 0 || ms->getNumOfMappings() == 0 || ms->get(0) == 0 ||
			ms->get(0)->getMolecule() == 0) {
		return 0.0;
	}

	Molecule *weightedMolecule = ms->get(0)->getMolecule();
	auto termPartnersMatch = [&](unsigned int ti) -> bool {
		if (!requiresPartnerCheck) return true;
		const std::uint64_t mask = conditionalTerms[ti].conditionMask;
		for (unsigned int ci = 0; ci < conditionComponentIndices.size(); ++ci) {
			if ((mask & (std::uint64_t(1) << ci)) == 0) continue;
			if (!conditionMatchesMolecule(weightedMolecule, ci)) return false;
		}
		return true;
	};
	if (singleConditionalTermFastPath) {
		std::uint64_t boundMask = weightedMolecule->getBoundComponentMask();
		return ((boundMask & conditionalComponentMasks[0]) == conditionalComponentMasks[0] &&
				termPartnersMatch(0))
			? conditionedEnergyRateFactor : baseEnergyRateFactor;
	}
	if (multiConditionalTermFastPath) {
		std::uint64_t boundMask = weightedMolecule->getBoundComponentMask();
		unsigned int activeTerms = 0;
		for (unsigned int ti = 0; ti < conditionalTerms.size(); ++ti) {
			std::uint64_t requiredMask = conditionalComponentMasks[ti];
			if ((boundMask & requiredMask) == requiredMask && termPartnersMatch(ti))
				activeTerms |= (1u << ti);
		}
		return conditionalRateFactors[activeTerms];
	}
	std::uint64_t conditionMask = 0;
	for (unsigned int ci=0; ci<conditionComponentIndices.size(); ci++) {
		if (conditionMatchesMolecule(weightedMolecule, ci))
			conditionMask |= (std::uint64_t(1) << ci);
	}

	double deltaG = baseEnergy;
	for (const auto &term : conditionalTerms) {
		if ((conditionMask & term.conditionMask) == term.conditionMask)
			deltaG += term.energyValue;
	}

	/* DOR's base rate carries exp(-Ea0/RT); this factor carries only the
	 * context-dependent Arrhenius contribution. */
	double energyCoefficient = isForward ? phi : (phi - 1.0);
	return std::exp(-(energyCoefficient * deltaG) / RT);
}

double EnergyRxnClass::exactRuleMonkey_a()
{
	/* Keep the same total-rate convention as DORRxnClass. The compact path is
	 * otherwise a two-reactant microscopic rule with the first reactant
	 * weighted by its context-dependent energy factor. */
	if (totalRateFlag) {
		double exact_a = baseRate;
		for (unsigned int i=0; i<n_reactants; i++) {
			if (getCorrectedReactantCount(i) == 0) exact_a = 0.0;
		}
		return exact_a;
	}

	if (simpleMembership && isForward && n_reactants == 2 &&
			DORreactantIndex == 0) {
		int partnerCount = partnerPool == 0 ? 0 : partnerPool->size();
		if (compactPartnerMappingSet == 0) return 0.0;

		double validPropensity = 0.0;
		for (int i=0; i<reactantTree->size(); ++i) {
			msPairBuffer[0] = reactantTree->getMappingSetByIndex(i);
			for (int j=0; j<partnerCount; ++j) {
				compactPartnerMappingSet->set(0,
						partnerPool->getByIndex(static_cast<unsigned int>(j)));
				msPairBuffer[1] = compactPartnerMappingSet;
				if (transformationSet->checkMolecularity(msPairBuffer))
					validPropensity += baseRate *
							reactantTree->getRateFactor(i);
			}
		}
		return validPropensity;
	}

	if (n_reactants != 2 || DORreactantIndex != 0)
		return DORRxnClass::exactRuleMonkey_a();

	/* The inherited DOR implementation expects a ReactantList at index 0,
	 * but the compact reaction stores the weighted first reactant in its
	 * ReactantTree. Enumerate the same valid pairs directly. */
	ReactantList *partnerList = reactantLists[1];
	if (partnerList == 0) return 0.0;

	double validPropensity = 0.0;
	for (int i=0; i<reactantTree->size(); ++i) {
		msPairBuffer[0] = reactantTree->getMappingSetByIndex(i);
		for (int j=0; j<partnerList->size(); ++j) {
			msPairBuffer[1] = partnerList->getMappingSetByIndex(j);
			if (transformationSet->checkMolecularity(msPairBuffer))
				validPropensity += baseRate * reactantTree->getRateFactor(i);
		}
	}
	return validPropensity;
}

void EnergyRxnClass::pickRuleMonkeyMappingSets(double random_A_number) const
{
	if (simpleMembership && isForward && n_reactants == 2 &&
			DORreactantIndex == 0) {
		int partnerCount = partnerPool == 0 ? 0 : partnerPool->size();
		if (partnerCount == 0 || reactantTree->size() == 0 ||
				compactPartnerMappingSet == 0)
			return;

		validPairsBuffer.clear();
		validWeightsBuffer.clear();
		double totalWeight = 0.0;
		for (int i=0; i<reactantTree->size(); ++i) {
			msPairBuffer[0] = reactantTree->getMappingSetByIndex(i);
			for (int j=0; j<partnerCount; ++j) {
				compactPartnerMappingSet->set(0,
						partnerPool->getByIndex(static_cast<unsigned int>(j)));
				msPairBuffer[1] = compactPartnerMappingSet;
				if (!transformationSet->checkMolecularity(msPairBuffer)) continue;

				validPairsBuffer.push_back(make_pair(i,j));
				double weight = reactantTree->getRateFactor(i);
				validWeightsBuffer.push_back(weight);
				totalWeight += weight;
			}
		}

		if (validPairsBuffer.empty() || totalWeight <= 0.0) return;

		double randNum = system->getRNG().random(totalWeight);
		double cumulative = 0.0;
		size_t selectedIndex = validPairsBuffer.size() - 1;
		for (size_t k=0; k<validPairsBuffer.size(); ++k) {
			cumulative += validWeightsBuffer[k];
			if (randNum <= cumulative) {
				selectedIndex = k;
				break;
			}
		}

		const pair<int,int> selected = validPairsBuffer[selectedIndex];
		mappingSet[0] = reactantTree->getMappingSetByIndex(selected.first);
		compactPartnerMappingSet->set(0,
				partnerPool->getByIndex(static_cast<unsigned int>(selected.second)));
		mappingSet[1] = compactPartnerMappingSet;
		return;
	}

	if (n_reactants != 2 || DORreactantIndex != 0) {
		DORRxnClass::pickRuleMonkeyMappingSets(random_A_number);
		return;
	}

	ReactantList *partnerList = reactantLists[1];
	if (partnerList == 0 || reactantTree->size() == 0 || partnerList->size() == 0)
		return;

	/* RuleMonkey promises to remove null molecularity events exactly. */
	validPairsBuffer.clear();
	validWeightsBuffer.clear();
	double totalWeight = 0.0;
	for (int i=0; i<reactantTree->size(); ++i) {
		msPairBuffer[0] = reactantTree->getMappingSetByIndex(i);
		for (int j=0; j<partnerList->size(); ++j) {
			msPairBuffer[1] = partnerList->getMappingSetByIndex(j);
			if (!transformationSet->checkMolecularity(msPairBuffer)) continue;

			validPairsBuffer.push_back(make_pair(i,j));
			double weight = reactantTree->getRateFactor(i);
			validWeightsBuffer.push_back(weight);
			totalWeight += weight;
		}
	}

	if (validPairsBuffer.empty() || totalWeight <= 0.0) return;

	double randNum = system->getRNG().random(totalWeight);
	double cumulative = 0.0;
	size_t selectedIndex = validPairsBuffer.size() - 1;
	for (size_t k=0; k<validPairsBuffer.size(); ++k) {
		cumulative += validWeightsBuffer[k];
		if (randNum <= cumulative) {
			selectedIndex = k;
			break;
		}
	}

	const pair<int,int> selected = validPairsBuffer[selectedIndex];
	mappingSet[0] = reactantTree->getMappingSetByIndex(selected.first);
	mappingSet[1] = partnerList->getMappingSetByIndex(selected.second);
}


/*
 * DOR2RxnClass
 */

DOR2RxnClass::DOR2RxnClass(
		string name,
		double baseRate,
		string baseRateName,
		TransformationSet *transformationSet,
		CompositeFunction *function1,
		CompositeFunction *function2,
		vector <string> &lfArgumentPointerNameList1,
		vector <string> &lfArgumentPointerNameList2,
		System *s
	) : ReactionClass(name,baseRate,baseRateName,transformationSet,s)
{
	//////////////////////////////////////////////////////////////////////////////////////////
	//Step 1: Find the DOR reactants, and make sure there are exactly 2.  DOR reactants
	//can be found because they have a LocalFunctionPointer Transformation that keeps
	//information about the pointer onto either a reactant species or a particular molecule
	//in the pattern.
	DORreactantIndex1 = -1;
	DORreactantIndex2 = -1;
	for (int r=0; (unsigned)r<n_reactants; r++) {

		for (int i=0; i < transformationSet->getNumOfTransformations(r); i++) {

			Transformation *transform = transformationSet->getTransformation(r,i);
			if((unsigned)transform->getType()==TransformationFactory::LOCAL_FUNCTION_REFERENCE) {

				if (DORreactantIndex1 ==-1){
					if ( transformationSet->getTemplateMolecule(r)->getMoleculeType()->isPopulationType() )
					{   // DOR reactant is a population!
						cout<<"Error when creating DOR2RxnClass: "<<name<<endl;
						cout<<"DOR reactant1 cannot be a population type."<<endl;
						throw std::runtime_error("NFsim runtime error in NFreactions/reactions/DORreaction.cpp:2013");
					}

					DORreactantIndex1 = r;
				}
				else if (DORreactantIndex1 == r) {
					// this is ok
				}
				else if (DORreactantIndex2 ==-1) {
					if ( transformationSet->getTemplateMolecule(r)->getMoleculeType()->isPopulationType() ) {
						// DOR reactant is a population!
						cout<<"Error when creating DOR2RxnClass: "<<name<<endl;
						cout<<"DOR reactant2 cannot be a population type."<<endl;
						throw std::runtime_error("NFsim runtime error in NFreactions/reactions/DORreaction.cpp:2026");
					}

					DORreactantIndex2 = r;
				}
				else if (DORreactantIndex2 == r) {
					// this is ok
				}
				else {
					cout<<"Error when creating DOR2RxnClass: "<<name<<endl;
					cout<<"DOR2 reactions only support two DOR reactants."<<endl;
					throw std::runtime_error("NFsim runtime error in NFreactions/reactions/DORreaction.cpp:2037");
				}
			}
		}
	}

	if (DORreactantIndex1==-1 || DORreactantIndex2==-1) {
		cout<<"Error when creating DOR2RxnClass: "<<name<<endl;
		cout<<"DOR2RxnClass requires pointers into two different reactant patterns, but fewer than 2 were found!"<<endl;
		throw std::runtime_error("NFsim runtime error in NFreactions/reactions/DORreaction.cpp:2046");
	}

	if(DEBUG_MESSAGE)cout<<"I determined that the DOR reactant1 is in fact: "<<DORreactantIndex1<<endl;
	if(DEBUG_MESSAGE)cout<<"I determined that the DOR reactant2 is in fact: "<<DORreactantIndex2<<endl;
	if(DEBUG_MESSAGE)cout<<"N_reactants: "<<transformationSet->getNreactants()<<endl;


	//////////////////////////////////////////////////////////////////////////////////////////
	//Step 2: Some bookkeeping so that we can quickly get the function values from a mapping set
	// Now that we have found the DOR reactant, which can potentially have multiple functions, lets
	// figure out which functions apply to which
	// vector <int> indexIntoMappingSet;    //list of the index into the transformations for each of the local functions
	// vector <double> localFunctionValue;  //list of the value of each of the local functions needed to evaluate the rate law

	// DOR reactant1
	//Array to double check that we have used all pointer references we have created
	bool *hasMatched1 = new bool [transformationSet->getNumOfTransformations(DORreactantIndex1)];
	for (int i=0; i<transformationSet->getNumOfTransformations(DORreactantIndex1); i++) hasMatched1[i]=false;

	//make sure that we have the right number of functions and argument names
	if((unsigned)function1->getNumOfArgs()!=lfArgumentPointerNameList1.size()) {
		cout<<"Error when creating DOR2RxnClass: "<<name<<endl;
		cout<<"Number of arguments in function1 and LocalFunctionArgumentPointerList1 size do not match!"<<endl;
		throw std::runtime_error("NFsim runtime error in NFreactions/reactions/DORreaction.cpp:2070");
	}

	n_argMolecules1=lfArgumentPointerNameList1.size();
	argIndexIntoMappingSet1 =  new int [n_argMolecules1];
	argMappedMolecule1 = new Molecule *[n_argMolecules1];
	argScope1 = new int [n_argMolecules1];

	for(int i=0; i<(int)lfArgumentPointerNameList1.size(); i++) {
		//Now search for the function argument...
		bool match = false;
		for(int k=0; k<transformationSet->getNumOfTransformations(DORreactantIndex1); k++) {
			Transformation *transform = transformationSet->getTransformation(DORreactantIndex1,k);
			if((unsigned)transform->getType()==TransformationFactory::LOCAL_FUNCTION_REFERENCE) {
				LocalFunctionReference *lfr = static_cast<LocalFunctionReference*>(transform);
				if(lfr->getPointerName()==lfArgumentPointerNameList1.at(i)) {
					//If we got here, we found a match, so remember the index of the transformation
					//so we can quickly get the value of the function for any mapping object we try
					//to push on the reactant Tree.

					argIndexIntoMappingSet1[i] =  k;
					argMappedMolecule1[i] = 0;
					argScope1[i] = lfr->getFunctionScope();

					hasMatched1[k]=true;
					match=true;
				}
			}
		}
		if(!match){  //If there was no match found, then we've got issues...
			cout<<"Error when creating DOR2 reaction: "<<name<<endl;
			cout<<"Could not find a match in the templateMolecules for a pointer reference to species/molecule: ";
			cout<<lfArgumentPointerNameList1.at(i)<<endl;
			throw std::runtime_error("NFsim runtime error in NFreactions/reactions/DORreaction.cpp:2103");
		}
	}

	//Just send out a warning if we didn't use one of the pointer references we were given
	for(int k=0; k<transformationSet->getNumOfTransformations(DORreactantIndex1); k++) {
		Transformation *transform = transformationSet->getTransformation(DORreactantIndex1,k);
		if((unsigned)transform->getType()==TransformationFactory::LOCAL_FUNCTION_REFERENCE) {
			if(!hasMatched1[k]) {
				cout<<endl<<"Warning!  when creating DOR2RxnClass: "<<name<<endl;
				cout<<"Pointer reference: "<<  static_cast<LocalFunctionReference*>(transform)->getPointerName();
				cout<<" that was provided is not used in the local function definition."<<endl;
			}
		}
	}
    // done with DOR reactant 1
	delete [] hasMatched1;


	// DOR reactant2
	//Array to double check that we have used all pointer references we have created
	bool *hasMatched2 = new bool [transformationSet->getNumOfTransformations(DORreactantIndex2)];
	for (int i=0; i<transformationSet->getNumOfTransformations(DORreactantIndex2); i++) hasMatched2[i]=false;

	//make sure that we have the right number of functions and argument names
	if((unsigned)function2->getNumOfArgs()!=lfArgumentPointerNameList2.size()) {
		cout<<"Error when creating DOR2RxnClass: "<<name<<endl;
		cout<<"Number of arguments in function2 and LocalFunctionArgumentPointerList2 size do not match!"<<endl;
		throw std::runtime_error("NFsim runtime error in NFreactions/reactions/DORreaction.cpp:2131");
	}

	n_argMolecules2=lfArgumentPointerNameList2.size();
	argIndexIntoMappingSet2 =  new int [n_argMolecules2];
	argMappedMolecule2 = new Molecule *[n_argMolecules2];
	argScope2 = new int [n_argMolecules2];

	for(int i=0; i<(int)lfArgumentPointerNameList2.size(); i++) {
		//Now search for the function argument...
		bool match = false;
		for(int k=0; k<transformationSet->getNumOfTransformations(DORreactantIndex2); k++) {
			Transformation *transform = transformationSet->getTransformation(DORreactantIndex2,k);
			if((unsigned)transform->getType()==TransformationFactory::LOCAL_FUNCTION_REFERENCE) {
				LocalFunctionReference *lfr = static_cast<LocalFunctionReference*>(transform);
				if(lfr->getPointerName()==lfArgumentPointerNameList2.at(i)) {
					//If we got here, we found a match, so remember the index of the transformation
					//so we can quickly get the value of the function for any mapping object we try
					//to push on the reactant Tree.

					argIndexIntoMappingSet2[i] =  k;
					argMappedMolecule2[i] = 0;
					argScope2[i] = lfr->getFunctionScope();

					hasMatched2[k]=true;
					match=true;
				}
			}
		}
		if(!match){  //If there was no match found, then we've got issues...
			cout<<"Error when creating DOR2 reaction: "<<name<<endl;
			cout<<"Could not find a match in the templateMolecules for a pointer reference to species/molecule: ";
			cout<<lfArgumentPointerNameList2.at(i)<<endl;
			throw std::runtime_error("NFsim runtime error in NFreactions/reactions/DORreaction.cpp:2164");
		}
	}



	//Just send out a warning if we didn't use one of the pointer references we were given
	for(int k=0; k<transformationSet->getNumOfTransformations(DORreactantIndex2); k++) {
		Transformation *transform = transformationSet->getTransformation(DORreactantIndex2,k);
		if((unsigned)transform->getType()==TransformationFactory::LOCAL_FUNCTION_REFERENCE) {
			if(!hasMatched2[k]) {
				cout<<endl<<"Warning!  when creating DOR2RxnClass: "<<name<<endl;
				cout<<"Pointer reference: "<<  static_cast<LocalFunctionReference*>(transform)->getPointerName();
				cout<<" that was provided is not used in the local function definition."<<endl;
			}
		}
	}
    // done with DOR reactant 2
	delete [] hasMatched2;


	//////////////////////////////////////////////////////////////////////////////////////////
	///  Step 3: Wheh! now we can finally get on the business of creating the reactant lists
	///  and the reactant tree and setting the usual reactionClass parameters

	//Remember that we are a DOR ReactionClass
	this->reactionType = ReactionClass::DOR2_RXN;

	//Set up the reactant trees
	reactantTree1 = new ReactantTree(this->DORreactantIndex1,transformationSet,32,this->system);
	reactantTree2 = new ReactantTree(this->DORreactantIndex2,transformationSet,32,this->system);
	msPairBuffer = new MappingSet*[2];

	//Set up the reactantLists
	reactantLists = new ReactantList *[n_reactants];
	for (unsigned int r=0; r<n_reactants; r++) {
		if( (signed)r!=this->DORreactantIndex1  &&  (signed)r!=this->DORreactantIndex2 )
			reactantLists[r]=(new ReactantList(r,transformationSet,25,this->system));
	}

	//Initialize a to zero
	this->a=0;

	//Set the actual functions
	this->cf1 = function1;
	this->cf2 = function2;
	this->hasRefreshedTimeDependentLocalFunctions = false;
	this->lastTimeDependentLocalFunctionRefresh = 0.0;

	//Add type I molecule dependencies, so that when this function
	//is reevaluated on a molecule, the molecule knows to update this reaction.
	//This is only necessary for the DOR reactants.
	cf1->addTypeIMoleculeDependency( reactantTemplates[DORreactantIndex1]->getMoleculeType() );
	cf2->addTypeIMoleculeDependency( reactantTemplates[DORreactantIndex2]->getMoleculeType() );
	if (cf1 != nullptr && s != nullptr) {
		cf1->setGlobalObservableDependency(this, s);
	}
	if (cf2 != nullptr && s != nullptr) {
		cf2->setGlobalObservableDependency(this, s);
	}

}


DOR2RxnClass::~DOR2RxnClass() {

	for(unsigned int r=0; r<n_reactants; r++) {
		if( r != DORreactantIndex1  && 	r != DORreactantIndex2 )
			delete reactantLists[r];
	}

	delete [] reactantLists;

	delete reactantTree1;
	delete reactantTree2;

	delete [] argIndexIntoMappingSet1;
	delete [] argIndexIntoMappingSet2;
	delete [] argMappedMolecule1;
	delete [] argMappedMolecule2;
	delete [] argScope1;
	delete [] argScope2;
	delete [] msPairBuffer;
}


void DOR2RxnClass::init() {

	//Here we have to tell the molecules that they are part of this function
	//and for single molecule functions, we have to tell them also that they are in
	//this function, so they need to update thier value should they be transformed
	for(unsigned int r=0; r<n_reactants; r++)
	{
		reactantTemplates[r]->getMoleculeType()->addReactionClass(this,r);
	}
}


void DOR2RxnClass::remove(Molecule *m, unsigned int reactantPos)
{
	// removing molecule from a DOR!!
	if(reactantPos==(unsigned)this->DORreactantIndex1){
		// handle the DOR reactant1
		int rxnIndex = m->getMoleculeType()->getRxnIndex(this,reactantPos);
		if(m->getRxnListMappingId(rxnIndex)>=0) {
			//cout<<"was in the tree, so we should remove"<<endl;
			reactantTree1->removeMappingSet(m->getRxnListMappingId(rxnIndex));
			m->setRxnListMappingId(rxnIndex,Molecule::NOT_IN_RXN);
		}
	}
	else if (reactantPos==(unsigned)this->DORreactantIndex2){
		// handle the DOR reactant2
		int rxnIndex = m->getMoleculeType()->getRxnIndex(this,reactantPos);
		if(m->getRxnListMappingId(rxnIndex)>=0) {
			//cout<<"was in the tree, so we should remove"<<endl;
			reactantTree2->removeMappingSet(m->getRxnListMappingId(rxnIndex));
			m->setRxnListMappingId(rxnIndex,Molecule::NOT_IN_RXN);
		}
	}
	else {
		// handle it normally...
		ReactantList *rl = reactantLists[reactantPos];
		int rxnIndex = m->getMoleculeType()->getRxnIndex(this,reactantPos);
		if(m->getRxnListMappingId(rxnIndex)>=0) {
			rl->removeMappingSet(m->getRxnListMappingId(rxnIndex));
			m->setRxnListMappingId(rxnIndex,Molecule::NOT_IN_RXN);
		}
	}
}


bool DOR2RxnClass::tryToAdd(Molecule *m, unsigned int reactantPos) {
	if (system != 0 && system->isProfilingEnabled())
		system->recordProfileMatchCandidate();


	// adding molecule to DOR2RxnClass
	//if(DEBUG_MESSAGE)m->printDetails();
	if (countsOncePerComplex(reactantPos) && m->getComplexID() >= 0 && m->getComplex() != 0) {
		if (reactantPos == (unsigned)DORreactantIndex1)
			reactantTree1->noteMappedComplexSize(m->getComplex()->getComplexSize());
		else if (reactantPos == (unsigned)DORreactantIndex2)
			reactantTree2->noteMappedComplexSize(m->getComplex()->getComplexSize());
		else
			reactantLists[reactantPos]->noteMappedComplexSize(m->getComplex()->getComplexSize());
	}
	if (reactantPos==(unsigned)this->DORreactantIndex1) {

		// handle the DOR reactant
		int rxnIndex = m->getMoleculeType()->getRxnIndex(this,reactantPos);

		if(reactantTree1->getHasClonedMappings()) {
			if(m->getRxnListMappingId(rxnIndex)>=0) {
				reactantTree1->removeMappingSet(m->getRxnListMappingId(rxnIndex));
				m->setRxnListMappingId(rxnIndex,Molecule::NOT_IN_RXN);
			}
		}

		if(m->getRxnListMappingId(rxnIndex)>=0) {
			// was in the tree, so checking if we should remove
			if(!reactantTemplates[reactantPos]->compare(m)) {
				// removing
				reactantTree1->removeMappingSet(m->getRxnListMappingId(rxnIndex));
				m->setRxnListMappingId(rxnIndex,Molecule::NOT_IN_RXN);
			} else {}
		} else {
			// wasn't in the tree, so trying to push and compare
			MappingSet *ms = reactantTree1->pushNextAvailableMappingSet();
			comparisonResult = reactantTemplates[reactantPos]->compare(m,reactantTree1,ms);
			if(!comparisonResult) {
			//if(!reactantTemplates[reactantPos]->compare(m,reactantTree1,ms)) {
				//cout<<"shouldn't be in the tree, so we pop"<<endl;
				reactantTree1->removeMappingSet(ms->getId());
			} else {
				//we are keeping it, so evaluate the function and confirm the push
				double localFunctionValue = evaluateLocalFunctions1(ms);
				//if(DEBUG_MESSAGE)cout<<"local function value is: "<<localFunctionValue<<endl;
				reactantTree1->confirmPush(ms->getId(),localFunctionValue);
				m->setRxnListMappingId(rxnIndex,ms->getId());
			}
		}
	}
	else if (reactantPos==(unsigned)this->DORreactantIndex2) {

		// handle the DOR reactant
		int rxnIndex = m->getMoleculeType()->getRxnIndex(this,reactantPos);

		if(reactantTree2->getHasClonedMappings()) {
			if(m->getRxnListMappingId(rxnIndex)>=0) {
				reactantTree2->removeMappingSet(m->getRxnListMappingId(rxnIndex));
				m->setRxnListMappingId(rxnIndex,Molecule::NOT_IN_RXN);
			}
		}

		if(m->getRxnListMappingId(rxnIndex)>=0) {
			// was in the tree, so checking if we should remove
			if(!reactantTemplates[reactantPos]->compare(m)) {
				// removing
				reactantTree2->removeMappingSet(m->getRxnListMappingId(rxnIndex));
				m->setRxnListMappingId(rxnIndex,Molecule::NOT_IN_RXN);
			} else {}
		} else {
			// wasn't in the tree, so trying to push and compare
			MappingSet *ms = reactantTree2->pushNextAvailableMappingSet();
			comparisonResult = reactantTemplates[reactantPos]->compare(m,reactantTree2,ms);
			if(!comparisonResult){
			//if(!reactantTemplates[reactantPos]->compare(m,reactantTree2,ms)) {
				//cout<<"shouldn't be in the tree, so we pop"<<endl;
				reactantTree2->removeMappingSet(ms->getId());
			} else {
				//we are keeping it, so evaluate the function and confirm the push
				double localFunctionValue = this->evaluateLocalFunctions2(ms);
				//if(DEBUG_MESSAGE)cout<<"local function value is: "<<localFunctionValue<<endl;
				reactantTree2->confirmPush(ms->getId(),localFunctionValue);
				m->setRxnListMappingId(rxnIndex,ms->getId());
			}
		}
	}
	else {
		//Get the specified reactantList
		ReactantList *rl = reactantLists[reactantPos];
		int rxnIndex = m->getMoleculeType()->getRxnIndex(this,reactantPos);

		if(rl->getHasClonedMappings()) {
			if(m->getRxnListMappingId(rxnIndex)>=0) {
				rl->removeMappingSet(m->getRxnListMappingId(rxnIndex));
				m->setRxnListMappingId(rxnIndex,Molecule::NOT_IN_RXN);
			}
		}

		//Here we get the standard update...
		if(m->getRxnListMappingId(rxnIndex)>=0) //If we are in this reaction...
		{
			if(!reactantTemplates[reactantPos]->compare(m)) {
				//cout<<"Removing molecule "<<m->getUniqueID()<<" which was at mappingSet: "<<m->getRxnListMappingId(rxnIndex)<<endl;
				rl->removeMappingSet(m->getRxnListMappingId(rxnIndex));
				m->setRxnListMappingId(rxnIndex,Molecule::NOT_IN_RXN);
			}

		} else {
			//Try to map it!
			MappingSet *ms = rl->pushNextAvailableMappingSet();
			comparisonResult = reactantTemplates[reactantPos]->compare(m,rl,ms);
			if(!comparisonResult) {
				//we must remove, if we did not match.  This will also remove
				//everything that was cloned off of the mapping set
				rl->removeMappingSet(ms->getId());
			} else {
				m->setRxnListMappingId(rxnIndex,ms->getId());
			}
		}
	}
	return true;
}


int DOR2RxnClass::getReactantCount(unsigned int reactantIndex) const
{
	if (reactantIndex==(unsigned)this->DORreactantIndex1) {
		return reactantTree1->size();
	}
	if (reactantIndex==(unsigned)this->DORreactantIndex2) {
		return reactantTree2->size();
	}
	return isPopulationType[reactantIndex] ?
		       reactantLists[reactantIndex]->getPopulation()
	         : reactantLists[reactantIndex]->size();
}


void DOR2RxnClass::collectReactantComplexKeys(unsigned int reactantIndex, vector<int> &out) const
{
	if (reactantIndex == (unsigned)DORreactantIndex1) {
		for (int i = 0; i < reactantTree1->size(); ++i) {
			MappingSet *ms = reactantTree1->getMappingSetByIndex(static_cast<unsigned int>(i));
			if (!ms || ms->getNumOfMappings() == 0) continue;
			Mapping *m0 = ms->get(0);
			if (m0 && m0->getMolecule()) {
				out.push_back(ReactionClass::complexIdentityKey(m0->getMolecule()));
			}
		}
		return;
	}
	if (reactantIndex == (unsigned)DORreactantIndex2) {
		for (int i = 0; i < reactantTree2->size(); ++i) {
			MappingSet *ms = reactantTree2->getMappingSetByIndex(static_cast<unsigned int>(i));
			if (!ms || ms->getNumOfMappings() == 0) continue;
			Mapping *m0 = ms->get(0);
			if (m0 && m0->getMolecule()) {
				out.push_back(ReactionClass::complexIdentityKey(m0->getMolecule()));
			}
		}
		return;
	}
	ReactantList *rl = reactantLists[reactantIndex];
	for (int i = 0; i < rl->size(); ++i) {
		MappingSet *ms = rl->getMappingSetByIndex(static_cast<unsigned int>(i));
		if (!ms || ms->getNumOfMappings() == 0) continue;
		Mapping *m0 = ms->get(0);
		if (m0 && m0->getMolecule()) {
			out.push_back(ReactionClass::complexIdentityKey(m0->getMolecule()));
		}
	}
}


int DOR2RxnClass::getCorrectedReactantCount(unsigned int reactantIndex) const
{
	if (countsOncePerComplex(reactantIndex)) {
		if (nonlinearCountsOncePerComplex(reactantIndex) &&
				reactantIndex < permutationSiblings.size() &&
				!permutationSiblings[reactantIndex].empty()) {
			return countUnionDistinctComplexes(reactantIndex);
		}
		if (reactantIndex == (unsigned)DORreactantIndex1) {
			return countDistinctComplexes(reactantTree1);
		}
		if (reactantIndex == (unsigned)DORreactantIndex2) {
			return countDistinctComplexes(reactantTree2);
		}
		return countDistinctComplexes(reactantLists[reactantIndex]);
	}

	if (reactantIndex==(unsigned)DORreactantIndex1) {
		return reactantTree1->size();
	}
	else if (reactantIndex==(unsigned)DORreactantIndex2) {
		return reactantTree2->size();
	}

	return isPopulationType[reactantIndex] ?
			   std::max( reactantLists[reactantIndex]->getPopulation()
			             - identicalPopCountCorrection[reactantIndex], 0 )
			 : reactantLists[reactantIndex]->size();
}



//This function takes a given mappingset and looks up the value of its local
//functions based on the local functions that were defined
double DOR2RxnClass::evaluateLocalFunctions1(MappingSet *ms)
{
	//cout << "DOR2RxnClass::evaluateLocalFunctions1(" << ms << ")" << endl;
	//cout << "n_argMolecules1: " << n_argMolecules1 << endl;
	//cout << "argIndexIntoMappingSet1: " << argIndexIntoMappingSet1[0] << endl;
	//Go through each function, and set the value of the function

	//Grab the molecules needed for the local function to evaluate
	for(int i=0; i < n_argMolecules1; i++) {
		argMappedMolecule1[i] = ms->get(argIndexIntoMappingSet1[i])->getMolecule();
	}
	//cout << "argMappedMolecule1: " << argMappedMolecule1[0]->getMoleculeTypeName() << endl;
	//cout << "argScope1: " << argScope1[0] << endl;

	// done setting molecules, so now calling the composite function evaluate method
	int * reactantCounts = new int[n_reactants];
	for(unsigned int r=0; r<n_reactants; r++) {
		reactantCounts[r] = getCorrectedReactantCount(r);
	}

	double value = cf1->evaluateOn(argMappedMolecule1, argScope1, reactantCounts, n_reactants);
	//cout << "return value=" << value << endl;

	delete [] reactantCounts;
	validateDorRateFactor(name, value);
	return value;
}


//This function takes a given mappingset and looks up the value of its local
//functions based on the local functions that were defined
double DOR2RxnClass::evaluateLocalFunctions2(MappingSet *ms)
{
	//cout << "DOR2RxnClass::evaluateLocalFunctions2(" << ms << ")" << endl;
	//cout << "mapping molecule type: " << ms->get(0)->getMolecule()->getMoleculeTypeName() << endl;
	//Go through each function, and set the value of the function

	//Grab the molecules needed for the local function to evaluate
	for (int i=0; i < n_argMolecules2; i++) {
		argMappedMolecule2[i] = ms->get(argIndexIntoMappingSet2[i])->getMolecule();
	}

	// done setting molecules, so now calling the composite function evaluate method
	int * reactantCounts = new int[n_reactants];
	for(unsigned int r=0; r<n_reactants; r++) {
		reactantCounts[r] = getCorrectedReactantCount(r);
	}

	double value = cf2->evaluateOn(argMappedMolecule2, argScope2, reactantCounts, n_reactants);
	//cout << "return value=" << value << endl;

	delete [] reactantCounts;
	validateDorRateFactor(name, value);
	return value;
}


double DOR2RxnClass::update_a() {
	refreshTimeDependentLocalFunctions();
	bool reactantCountDirty = false;
	const bool tracksReactantCount =
		(cf1 != nullptr && cf1->getNumOfReactantCounts() > 0) ||
		(cf2 != nullptr && cf2->getNumOfReactantCounts() > 0);
	if (tracksReactantCount) {
		if (lastEvaluatedReactantCounts.size() != n_reactants) {
			lastEvaluatedReactantCounts.resize(n_reactants, -1);
		}
		for (unsigned int r = 0; r < n_reactants; ++r) {
			const int currentCount = getCorrectedReactantCount(r);
			if (lastEvaluatedReactantCounts[r] != currentCount) {
				lastEvaluatedReactantCounts[r] = currentCount;
				reactantCountDirty = true;
			}
		}
	}
	if (globalObsDirty || reactantCountDirty) {
		globalObsDirty = false;
		for (int i = 0; i < reactantTree1->size(); ++i) {
			MappingSet *ms = reactantTree1->getMappingSetByIndex(static_cast<unsigned int>(i));
			if (ms == nullptr) continue;
			reactantTree1->updateValue(ms->getId(), evaluateLocalFunctions1(ms));
		}
		for (int i = 0; i < reactantTree2->size(); ++i) {
			MappingSet *ms = reactantTree2->getMappingSetByIndex(static_cast<unsigned int>(i));
			if (ms == nullptr) continue;
			reactantTree2->updateValue(ms->getId(), evaluateLocalFunctions2(ms));
		}
	}
	if (useRuleMonkey) {
		a = exactRuleMonkey_a();
		return a;
	}
	a = baseRate;
	//cout << "> DOR2RxnClass::update_a()" << endl;
	//cout << "baseRate=" << baseRate << endl;
	for (unsigned int i=0; i<n_reactants; i++) {
		if (i==(unsigned int)DORreactantIndex1) {
			a *= countsOncePerComplex(i)
					? perComplexRateFactorSum(reactantTree1)
					: reactantTree1->getRateFactorSum();
			//cout << i << ":rateFactorSum1=" << reactantTree1->getRateFactorSum() << endl;
		}
		else if (i==(unsigned int)DORreactantIndex2) {
			a *= countsOncePerComplex(i)
					? perComplexRateFactorSum(reactantTree2)
					: reactantTree2->getRateFactorSum();
			//cout << i << ":rateFactorSum2=" << reactantTree2->getRateFactorSum() << endl;
		}
		else {
			a*=(double)getCorrectedReactantCount(i);
			//cout << i << ":ReactantCount=" << (double)getCorrectedReactantCount(i) << endl;
		}
	}
	a *= siblingComplexScaleFactor(DORreactantIndex1, DORreactantIndex2);
	//cout << "update_a=" << a << endl;
	return a;
}


void DOR2RxnClass::refreshTimeDependentLocalFunctions() {
	const bool hasTimeDependentLocalFunction =
		(cf1 != nullptr && cf1->hasTimeDependentLocalFunction()) ||
		(cf2 != nullptr && cf2->hasTimeDependentLocalFunction());
	if (!hasTimeDependentLocalFunction) return;
	const double currentTime = system->getCurrentTime();
	if (hasRefreshedTimeDependentLocalFunctions &&
		lastTimeDependentLocalFunctionRefresh == currentTime) {
		return;
	}
	hasRefreshedTimeDependentLocalFunctions = true;
	lastTimeDependentLocalFunctionRefresh = currentTime;
	if (cf1 != nullptr && cf1->hasTimeDependentLocalFunction()) {
		for (int i = 0; i < reactantTree1->size(); ++i) {
			MappingSet *ms = reactantTree1->getMappingSetByIndex(static_cast<unsigned int>(i));
			if (ms == nullptr) continue;
			reactantTree1->updateValue(ms->getId(), evaluateLocalFunctions1(ms));
		}
	}
	if (cf2 != nullptr && cf2->hasTimeDependentLocalFunction()) {
		for (int i = 0; i < reactantTree2->size(); ++i) {
			MappingSet *ms = reactantTree2->getMappingSetByIndex(static_cast<unsigned int>(i));
			if (ms == nullptr) continue;
			reactantTree2->updateValue(ms->getId(), evaluateLocalFunctions2(ms));
		}
	}
}

double DOR2RxnClass::exactRuleMonkey_a()
{
	if(this->totalRateFlag) {
		double exact_a = baseRate;
		for(unsigned int i=0; i<n_reactants; i++) {
			if(getCorrectedReactantCount(i)==0) exact_a = 0.0;
		}
		return exact_a;
	}

	double validCombinations = 0.0;
	if (n_reactants == 0) {
		validCombinations = 1.0;
	} else if (n_reactants == 1) {
		if (0 == DORreactantIndex1) {
			validCombinations = countsOncePerComplex(0)
					? perComplexRateFactorSum(reactantTree1)
					: reactantTree1->getRateFactorSum();
		} else if (0 == DORreactantIndex2) {
			validCombinations = countsOncePerComplex(0)
					? perComplexRateFactorSum(reactantTree2)
					: reactantTree2->getRateFactorSum();
		} else {
			validCombinations = getCorrectedReactantCount(0);
		}
	} else if (n_reactants == 2) {
		static thread_local vector<MappingSet*> reps0, reps1;
		static thread_local vector<int> idx0, idx1;
		auto collectFor = [&](int r, vector<MappingSet*> &reps, vector<int> &idx) {
			if (r == DORreactantIndex1)
				collectReactantRepresentatives(reactantTree1, countsOncePerComplex(r), reps, &idx);
			else if (r == DORreactantIndex2)
				collectReactantRepresentatives(reactantTree2, countsOncePerComplex(r), reps, &idx);
			else
				collectReactantRepresentatives(reactantLists[r], countsOncePerComplex(r), reps, &idx);
		};
		collectFor(0, reps0, idx0);
		collectFor(1, reps1, idx1);
		double totalCombinations = 1.0;
		for (unsigned int i=0; i<n_reactants; i++) {
			if (i==(unsigned int)DORreactantIndex1) {
				totalCombinations *= countsOncePerComplex(i)
						? perComplexRateFactorSum(reactantTree1)
						: reactantTree1->getRateFactorSum();
			} else if (i==(unsigned int)DORreactantIndex2) {
				totalCombinations *= countsOncePerComplex(i)
						? perComplexRateFactorSum(reactantTree2)
						: reactantTree2->getRateFactorSum();
			} else {
				totalCombinations *= (double)(countsOncePerComplex(i)
						? countSelfDistinctComplexes(i)
						: getCorrectedReactantCount(i));
			}
		}

		double invalidCombinations = 0;

		for (size_t i = 0; i < reps0.size(); ++i) {
			msPairBuffer[0] = reps0[i];
			for (size_t j = 0; j < reps1.size(); ++j) {
				msPairBuffer[1] = reps1[j];
				
				if (!transformationSet->checkMolecularity(msPairBuffer)) {
					double weight0 = (0 == DORreactantIndex1) ? reactantTree1->getRateFactor(idx0[i]) :
					                 ((0 == DORreactantIndex2) ? reactantTree2->getRateFactor(idx0[i]) : 1.0);
					double weight1 = (1 == DORreactantIndex1) ? reactantTree1->getRateFactor(idx1[j]) :
					                 ((1 == DORreactantIndex2) ? reactantTree2->getRateFactor(idx1[j]) : 1.0);
					invalidCombinations += (weight0 * weight1);
				}
			}
		}
		validCombinations = totalCombinations - invalidCombinations;
		if (validCombinations < 0) validCombinations = 0;
	} else {
		validCombinations = 1.0;
		for (unsigned int i=0; i<n_reactants; i++) {
			if (i==(unsigned int)DORreactantIndex1) {
				validCombinations *= countsOncePerComplex(i)
						? perComplexRateFactorSum(reactantTree1)
						: reactantTree1->getRateFactorSum();
			} else if (i==(unsigned int)DORreactantIndex2) {
				validCombinations *= countsOncePerComplex(i)
						? perComplexRateFactorSum(reactantTree2)
						: reactantTree2->getRateFactorSum();
			} else {
				validCombinations*=(double)getCorrectedReactantCount(i);
			}
		}
		validCombinations *= siblingComplexScaleFactor(DORreactantIndex1, DORreactantIndex2);
	}

	return validCombinations * baseRate;
}


void DOR2RxnClass::pickRuleMonkeyMappingSets(double random_A_number) const
{
	auto pickIndependent = [&]() {
		for(unsigned int i=0; i<n_reactants; i++) {
			if( i!=(unsigned)DORreactantIndex1 && i!=(unsigned)DORreactantIndex2) {
				if ( isPopulationType[i] ) {
					reactantLists[i]->pickRandomFromPopulation(mappingSet[i], system->getMappingRNG());
				} else if ( nonlinearCountsOncePerComplex(i) ) {
					pickRandomPerComplex(reactantLists[i], mappingSet[i], system->getMappingRNG());
				} else {
					reactantLists[i]->pickRandom(mappingSet[i], system->getMappingRNG());
				}
			}
		}

		if (countsOncePerComplex(DORreactantIndex1)) {
			double r1 = system->getRNG().random(perComplexRateFactorSum(reactantTree1));
			pickPerComplexFromTree(reactantTree1, mappingSet[DORreactantIndex1], r1);
		} else {
			double r1 = system->getRNG().random(reactantTree1->getRateFactorSum());
			reactantTree1->pickReactantFromValue(mappingSet[DORreactantIndex1], r1, 1.0);
		}

		if (countsOncePerComplex(DORreactantIndex2)) {
			double r2 = system->getRNG().random(perComplexRateFactorSum(reactantTree2));
			pickPerComplexFromTree(reactantTree2, mappingSet[DORreactantIndex2], r2);
		} else {
			double r2 = system->getRNG().random(reactantTree2->getRateFactorSum());
			reactantTree2->pickReactantFromValue(mappingSet[DORreactantIndex2], r2, 1.0);
		}
	};

	if (n_reactants != 2 || totalRateFlag) {
		pickIndependent();
		return;
	}

	static thread_local vector<MappingSet*> reps0, reps1;
	static thread_local vector<int> idx0, idx1;
	auto collectFor = [&](int r, vector<MappingSet*> &reps, vector<int> &idx) {
		if (r == DORreactantIndex1)
			collectReactantRepresentatives(reactantTree1, countsOncePerComplex(r), reps, &idx);
		else if (r == DORreactantIndex2)
			collectReactantRepresentatives(reactantTree2, countsOncePerComplex(r), reps, &idx);
		else
			collectReactantRepresentatives(reactantLists[r], countsOncePerComplex(r), reps, &idx);
	};
	collectFor(0, reps0, idx0);
	collectFor(1, reps1, idx1);

	validPairsBuffer.clear();
	validWeightsBuffer.clear();
	double totalWeight = 0.0;

	for (size_t i = 0; i < reps0.size(); ++i) {
		msPairBuffer[0] = reps0[i];
		for (size_t j = 0; j < reps1.size(); ++j) {
			msPairBuffer[1] = reps1[j];

			if (transformationSet->checkMolecularity(msPairBuffer)) {
				validPairsBuffer.push_back(make_pair(static_cast<int>(i), static_cast<int>(j)));
				double weight0 = (0 == DORreactantIndex1) ? reactantTree1->getRateFactor(idx0[i]) :
				                 ((0 == DORreactantIndex2) ? reactantTree2->getRateFactor(idx0[i]) : 1.0);
				double weight1 = (1 == DORreactantIndex1) ? reactantTree1->getRateFactor(idx1[j]) :
				                 ((1 == DORreactantIndex2) ? reactantTree2->getRateFactor(idx1[j]) : 1.0);

				double weight = weight0 * weight1;
				validWeightsBuffer.push_back(weight);
				totalWeight += weight;
			}
		}
	}

	if (validPairsBuffer.empty() || totalWeight <= 0) {
		pickIndependent();
		return;
	}

	// Never select a zero-weight pair even on RNG underflow or rounding.
	double randNum = system->getRNG().random(totalWeight);
	double cumulative = 0.0;
	int selectedIndex = -1;
	int lastPositiveIndex = -1;
	for (size_t k = 0; k < validPairsBuffer.size(); ++k) {
		const double w = validWeightsBuffer[k];
		if (!(w > 0.0)) continue;
		lastPositiveIndex = static_cast<int>(k);
		cumulative += w;
		if (randNum <= cumulative) {
			selectedIndex = static_cast<int>(k);
			break;
		}
	}
	if (selectedIndex < 0) {
		selectedIndex = lastPositiveIndex >= 0
			? lastPositiveIndex
			: static_cast<int>(validPairsBuffer.size()) - 1;
	}

	int i = validPairsBuffer[selectedIndex].first;
	int j = validPairsBuffer[selectedIndex].second;

	mappingSet[0] = reps0[static_cast<size_t>(i)];
	mappingSet[1] = reps1[static_cast<size_t>(j)];
}

void DOR2RxnClass::pickMappingSets(double randNumber) const
{
	if (useRuleMonkey) {
		pickRuleMonkeyMappingSets(randNumber);
		return;
	}
	for(unsigned int i=0; i<n_reactants; i++) {
		if( i!=(unsigned)DORreactantIndex1 && i!=(unsigned)DORreactantIndex2) {
			if ( isPopulationType[i] ) {
				reactantLists[i]->pickRandomFromPopulation(mappingSet[i], system->getMappingRNG());
			} else if ( nonlinearCountsOncePerComplex(i) ) {
				pickRandomPerComplex(reactantLists[i], mappingSet[i], system->getMappingRNG());
			} else {
				reactantLists[i]->pickRandom(mappingSet[i], system->getMappingRNG());
			}
		}
	}

	if (countsOncePerComplex(DORreactantIndex1)) {
		double randNumber1 = system->getRNG().random( perComplexRateFactorSum(reactantTree1) );
		pickPerComplexFromTree( reactantTree1, mappingSet[DORreactantIndex1], randNumber1 );
	} else {
		double randNumber1 = system->getRNG().random( reactantTree1->getRateFactorSum() );
		reactantTree1->pickReactantFromValue( mappingSet[DORreactantIndex1], randNumber1, 1.0);
	}

	if (countsOncePerComplex(DORreactantIndex2)) {
		double randNumber2 = system->getRNG().random( perComplexRateFactorSum(reactantTree2) );
		pickPerComplexFromTree( reactantTree2, mappingSet[DORreactantIndex2], randNumber2 );
	} else {
		double randNumber2 = system->getRNG().random( reactantTree2->getRateFactorSum() );
		reactantTree2->pickReactantFromValue( mappingSet[DORreactantIndex2], randNumber2, 1.0);
	}
}


void DOR2RxnClass::notifyRateFactorChange(Molecule * m, int reactantIndex, int rxnListIndex) {
	if (reactantIndex==DORreactantIndex1) {
		double newValue = evaluateLocalFunctions1(reactantTree1->getMappingSet(rxnListIndex));
		reactantTree1->updateValue(rxnListIndex,newValue);
	}
	else if (reactantIndex==DORreactantIndex2) {
		double newValue = evaluateLocalFunctions2(reactantTree2->getMappingSet(rxnListIndex));
		reactantTree2->updateValue(rxnListIndex,newValue);
	}
	else {
		cout<<"Internal Error in DORRxnClass::notifyRateFactorChange!!  : trying to change a rate\n";
		cout<<"factor of a non-DOR reactant.  That means this function was called in error!\n";
		throw std::runtime_error("NFsim runtime error in NFreactions/reactions/DORreaction.cpp:2841");
	}
}


void DOR2RxnClass::printDetails() const
{
	cout<<"DOR2RxnClass: " << name <<"  ( baseRate="<<baseRate<<",  a="<<a<<", fired="<<fireCounter<<" times )"<<endl;
	for(unsigned int r=0; r<n_reactants; r++)
	{
		if( r==(unsigned)DORreactantIndex1) {
			cout<<"      -(DOR1) |"<< getReactantCount(r)<<" mappings|\t";
			cout<<reactantTemplates[r]->getPatternString()<<"\n";
			cout<<"             (rateFactorSum="<<reactantTree1->getRateFactorSum();
			cout<<")."<<endl;
		}
		else if( r==(unsigned)DORreactantIndex2) {
			cout<<"      -(DOR2) |"<< getReactantCount(r)<<" mappings|\t";
			cout<<reactantTemplates[r]->getPatternString()<<"\n";
			cout<<"             (rateFactorSum="<<reactantTree2->getRateFactorSum();
			cout<<")."<<endl;
		} else {
			cout<<"      -|"<< getReactantCount(r)<<" mappings|\t";
			cout<<reactantTemplates[r]->getPatternString()<<"\n";

		}
	}

	if (n_reactants==0)
		cout << "      >No Reactants: so this rule either creates new species or does nothing."<<endl;
}
