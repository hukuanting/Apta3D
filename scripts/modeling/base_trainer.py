class BaseTrainer:
    def __init__(self, config):
        self.config = config
    
    def train(self):
        raise NotImplementedError
    
    def save_checkpoint(self, path):
        pass
    
    def load_checkpoint(self, path):
        pass
