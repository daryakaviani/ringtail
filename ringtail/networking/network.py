import socket
import pickle
import threading
from typing import Dict, Any, Callable
from queue import Queue

class NetworkManager:
    """manages peer-to-peer connections between parties"""
    
    def __init__(self, party_id: int, num_parties: int, base_port: int = 5000):

        self.party_id = party_id
        self.num_parties = num_parties
        self.base_port = base_port
        
        self.connections = {}  # party_id -> socket
        self.listen_socket = None
        self.message_handlers = {}  # message_type -> handler_function
        self.running = False
    
    def start(self):
        """start listening for incoming connections"""
        self.running = True
        self.listen_socket = socket.socket(socket.AF_INET, socket.SOCK_STREAM)
        self.listen_socket.setsockopt(socket.SOL_SOCKET, socket.SO_REUSEADDR, 1)
        
        port = self.base_port + self.party_id
        self.listen_socket.bind(('localhost', port))
        self.listen_socket.listen(self.num_parties)
        
        listen_thread = threading.Thread(target=self._listen_loop, daemon=True)
        listen_thread.start()
        
        print(f"[party {self.party_id}] listening on port {port}")
    
    def connect_to_party(self, other_id: int):
        """establish connection to another party"""
        if other_id == self.party_id:
            return
        
        port = self.base_port + other_id
        sock = socket.socket(socket.AF_INET, socket.SOCK_STREAM)
        
        max_retries = 5
        for attempt in range(max_retries):
            try:
                sock.connect(('localhost', port))
                self.connections[other_id] = sock
                print(f"[party {self.party_id}] connected to party {other_id}")
                return
            except ConnectionRefusedError:
                if attempt < max_retries - 1:
                    import time
                    time.sleep(0.5)
                else:
                    raise
    
    def send_to_party(self, other_id: int, message_type: str, data: Any):
        """send message to another party"""
        if other_id not in self.connections:
            raise ValueError(f"not connected to party {other_id}")
        
        message = {
            'type': message_type,
            'sender': self.party_id,
            'data': data
        }
        
        serialized = pickle.dumps(message)
        length = len(serialized)
        
        sock = self.connections[other_id]
        sock.sendall(length.to_bytes(4, 'big'))
        sock.sendall(serialized)
    
    def broadcast(self, message_type: str, data: Any):
        for other_id in range(self.num_parties):
            if other_id != self.party_id and other_id in self.connections:
                self.send_to_party(other_id, message_type, data)
    
    def register_handler(self, message_type: str, handler: Callable):
        """register handler for specific message type"""
        self.message_handlers[message_type] = handler
    
    def _listen_loop(self):
        """listen for incoming connections"""
        while self.running:
            try:
                conn, addr = self.listen_socket.accept()
                thread = threading.Thread(
                    target=self._handle_connection,
                    args=(conn,),
                    daemon=True
                )
                thread.start()
            except Exception as e:
                if self.running:
                    print(f"[party {self.party_id}] error accepting connection: {e}")
    
    def _handle_connection(self, conn: socket.socket):
        """handle incoming messages from a connection"""
        while self.running:
            try:
                length_bytes = conn.recv(4)
                if not length_bytes:
                    break
                
                length = int.from_bytes(length_bytes, 'big')
                
                data = b''
                while len(data) < length:
                    chunk = conn.recv(min(length - len(data), 4096))
                    if not chunk:
                        break
                    data += chunk
                
                message = pickle.loads(data)
                
                # dispatch to handler
                msg_type = message['type']
                if msg_type in self.message_handlers:
                    self.message_handlers[msg_type](message)
            
            except Exception as e:
                print(f"[party {self.party_id}] error handling message: {e}")
                break
        
        conn.close()
    
    def stop(self):
        self.running = False
        if self.listen_socket:
            self.listen_socket.close()
        for sock in self.connections.values():
            sock.close()